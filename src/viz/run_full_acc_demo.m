function results = run_full_acc_demo(cfg, opts)
%RUN_FULL_ACC_DEMO Execute the full 77 GHz MIMO FMCW Radar ACC demo (Stages 1-7).
%   results = run_full_acc_demo() runs the 25 s highway cut-in scenario using
%   default_config(), logs end-to-end radar/tracking/ACC metrics, and renders
%   a 4-panel summary figure.
%   results = run_full_acc_demo(cfg, Name=Value) overrides configuration or
%   demo options.
%
%   Name-Value Options:
%       aoa_method       - 'cbf' or 'music' (default: 'cbf')
%       noise_power      - Complex AWGN variance per IF sample (default: 0.01)
%       rng_seed         - Base RNG seed for reproducible noise (default: 4000)
%       snapshot_time_s  - Timestamp for Range-Doppler snapshot panel [s] (default: 12.0)
%       show_plot        - Display summary figure (default: true)
%       save_figure_path - Optional PNG path to export summary figure (default: "")
%       verbose          - Print summary metrics to command window (default: true)
%
%   Outputs:
%       results          - Struct containing time histories, snapshot, metrics, and fig handle

    arguments
        cfg struct = struct()
        opts.aoa_method (1,1) string {mustBeMember(opts.aoa_method, ["cbf", "music"])} = "cbf"
        opts.noise_power (1,1) double {mustBeNonnegative} = 0.01
        opts.rng_seed (1,1) double {mustBeInteger} = 4000
        opts.snapshot_time_s (1,1) double {mustBeNonnegative} = 12.0
        opts.show_plot (1,1) logical = true
        opts.save_figure_path (1,1) string = ""
        opts.verbose (1,1) logical = true
    end

    ensure_project_paths();

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    dt = cfg.sim.dt;
    env = scenario_cut_in(cfg);
    n_steps = round(cfg.sim.T_end / dt);
    snapshot_step = max(1, min(n_steps, round(opts.snapshot_time_s / dt) + 1));

    t_vec = zeros(1, n_steps);
    ego_vx = zeros(1, n_steps);
    ego_ax = zeros(1, n_steps);
    tgt1_vx = zeros(1, n_steps);
    gt_x = nan(2, n_steps);
    gt_y = nan(2, n_steps);
    gt_vx = nan(2, n_steps);

    lead_id = zeros(1, n_steps);
    lead_x = nan(1, n_steps);
    lead_y = nan(1, n_steps);
    lead_vx = nan(1, n_steps);
    d_desired = nan(1, n_steps);
    is_follow = false(1, n_steps);
    is_cut_in = false(1, n_steps);
    num_dets = zeros(1, n_steps);
    num_tracks = zeros(1, n_steps);

    trk_state = [];
    sel_state = [];
    acc_state = [];
    snapshot = struct();

    t_wall_start = tic;

    for k = 1:n_steps
        t_vec(k) = env.t;
        ego_vx(k) = env.ego.vx;
        tgt1_vx(k) = env.targets(1).vx;

        for j = 1:numel(env.targets)
            gt_x(j, k) = env.targets(j).x - env.ego.x;
            gt_y(j, k) = env.targets(j).y - env.ego.y;
            gt_vx(j, k) = env.targets(j).vx - env.ego.vx;
        end

        % Stage 2: 77 GHz MIMO FMCW IF signal generation
        [if_cube, radar_meta] = simulate_fmcw_frame( ...
            env, cfg, noise_power=opts.noise_power, rng_seed=opts.rng_seed + k);

        % Stage 3: 2D Range-Doppler FFT & CA-CFAR detection
        [dets, rd_out] = process_range_doppler(if_cube, cfg);
        num_dets(k) = numel(dets);

        % Stage 4: MIMO virtual array AoA estimation
        [aoas, aoa_info] = estimate_aoa_mimo(dets, cfg, method=opts.aoa_method);

        % Stage 5: Multi-target Kalman tracking (ego-accel compensated)
        [conf_trks, trk_state, ~] = track_targets_kalman( ...
            trk_state, aoas, dt, cfg, ego_ax=env.ego.ax);
        num_tracks(k) = numel(conf_trks);

        % Stage 6: Ego-lane target selection & cut-in handover
        [lead, sel_state, sel_info] = select_lead_vehicle(conf_trks, sel_state, cfg);

        % Stage 7: ACC longitudinal control
        [ax_cmd, acc_state, acc_info] = compute_acc_control(env.ego, lead, acc_state, cfg);

        ego_ax(k) = ax_cmd;
        d_desired(k) = acc_info.d_desired;
        is_follow(k) = strcmp(acc_info.mode, 'follow');

        if sel_info.has_lead
            lead_id(k) = lead.id;
            lead_x(k) = lead.x_m;
            lead_y(k) = lead.y_m;
            lead_vx(k) = lead.vx_mps;
            is_cut_in(k) = lead.is_cut_in;
        end

        if k == snapshot_step
            snapshot = struct( ...
                't',          env.t, ...
                'rd_out',     rd_out, ...
                'dets',       dets, ...
                'aoas',       aoas, ...
                'aoa_info',   aoa_info, ...
                'radar_meta', radar_meta ...
            );
        end

        % Step Stage 1 kinematics with ACC command
        env = step_environment(env, dt, ax_cmd);
    end

    elapsed_s = toc(t_wall_start);

    % Compute end-to-end performance metrics
    first_acq_idx = find(lead_id > 0, 1, 'first');
    if isempty(first_acq_idx)
        t_cutin_acq_s = NaN;
        t_cutin_y_m = NaN;
    else
        t_cutin_acq_s = t_vec(first_acq_idx);
        t_cutin_y_m = gt_y(1, first_acq_idx);
    end

    valid_lead = ~isnan(lead_x);
    rmse_x_m = sqrt(mean((lead_x(valid_lead) - gt_x(1, valid_lead)).^2));
    rmse_y_m = sqrt(mean((lead_y(valid_lead) - gt_y(1, valid_lead)).^2));
    rmse_vx_mps = sqrt(mean((lead_vx(valid_lead) - gt_vx(1, valid_lead)).^2));

    metrics = struct( ...
        'num_frames',          n_steps, ...
        'mean_frame_time_ms',  1000.0 * elapsed_s / n_steps, ...
        't_cutin_acq_s',       t_cutin_acq_s, ...
        't_cutin_y_m',         t_cutin_y_m, ...
        'min_gap_m',           min(gt_x(1, :)), ...
        'final_gap_m',         gt_x(1, end), ...
        'min_ego_speed_mps',   min(ego_vx), ...
        'max_ego_speed_mps',   max(ego_vx), ...
        'final_ego_speed_mps', ego_vx(end), ...
        'min_ax_mps2',         min(ego_ax), ...
        'max_ax_mps2',         max(ego_ax), ...
        'max_abs_jerk_mps3',   max(abs(diff(ego_ax)) / dt), ...
        'follow_fraction',     mean(is_follow), ...
        'rmse_x_m',            rmse_x_m, ...
        'rmse_y_m',            rmse_y_m, ...
        'rmse_vx_mps',         rmse_vx_mps ...
    );

    if opts.verbose
        fprintf('=== 77 GHz MIMO FMCW Radar ACC End-to-End Summary ===\n');
        fprintf('  Frames simulated     : %d (%.2f s @ dt=%.2f s, %.2f ms/frame)\n', ...
            metrics.num_frames, cfg.sim.T_end, dt, metrics.mean_frame_time_ms);
        fprintf('  AoA estimator        : %s (%d virtual Rx elements)\n', ...
            upper(char(opts.aoa_method)), cfg.radar.num_tx * cfg.radar.num_rx);
        fprintf('  Cut-in handover      : t = %.2f s (y_rel = %.2f m)\n', ...
            metrics.t_cutin_acq_s, metrics.t_cutin_y_m);
        fprintf('  Lead tracking RMSE   : x = %.3f m, y = %.3f m, vx = %.3f m/s\n', ...
            metrics.rmse_x_m, metrics.rmse_y_m, metrics.rmse_vx_mps);
        fprintf('  Ego speed [min, end] : [%.2f, %.2f] m/s (v_set = %.1f m/s)\n', ...
            metrics.min_ego_speed_mps, metrics.final_ego_speed_mps, cfg.ego.v_set);
        fprintf('  Gap [min, final]     : [%.2f, %.2f] m\n', ...
            metrics.min_gap_m, metrics.final_gap_m);
        fprintf('  Accel [min, max]     : [%.2f, %.2f] m/s^2 (max |jerk| = %.2f m/s^3)\n', ...
            metrics.min_ax_mps2, metrics.max_ax_mps2, metrics.max_abs_jerk_mps3);
    end

    fig = [];
    if opts.show_plot || strlength(opts.save_figure_path) > 0
        fig = plot_summary_figure( ...
            t_vec, ego_vx, ego_ax, tgt1_vx, gt_x, gt_y, lead_x, lead_y, ...
            d_desired, is_follow, snapshot, metrics, cfg, opts.show_plot);
        if strlength(opts.save_figure_path) > 0
            exportgraphics(fig, opts.save_figure_path, 'Resolution', 150);
        end
    end

    results = struct( ...
        't',          t_vec, ...
        'ego_vx',     ego_vx, ...
        'ego_ax',     ego_ax, ...
        'tgt1_vx',    tgt1_vx, ...
        'gt_x',       gt_x, ...
        'gt_y',       gt_y, ...
        'gt_vx',      gt_vx, ...
        'lead_id',    lead_id, ...
        'lead_x',     lead_x, ...
        'lead_y',     lead_y, ...
        'lead_vx',    lead_vx, ...
        'd_desired',  d_desired, ...
        'is_follow',  is_follow, ...
        'is_cut_in',  is_cut_in, ...
        'num_dets',   num_dets, ...
        'num_tracks', num_tracks, ...
        'snapshot',   snapshot, ...
        'metrics',    metrics, ...
        'fig',        fig ...
    );
end

function fig = plot_summary_figure( ...
    t_vec, ego_vx, ego_ax, tgt1_vx, gt_x, gt_y, lead_x, lead_y, ...
    d_desired, is_follow, snapshot, metrics, cfg, show_plot)
%PLOT_SUMMARY_FIGURE Render 4-panel end-to-end radar & ACC summary figure.
    if show_plot
        vis = 'on';
    else
        vis = 'off';
    end

    fig = figure('Name', '77 GHz MIMO FMCW Radar ACC: End-to-End Summary', ...
        'Color', 'w', 'Position', [80, 60, 1180, 780], 'Visible', vis);

    % Panel 1: Range-Doppler Map snapshot with CA-CFAR detections
    ax1 = subplot(2, 2, 1);
    rd = snapshot.rd_out;
    rd_norm_db = rd.rd_map_db - max(rd.rd_map_db(:));
    imagesc(ax1, rd.velocity_axis, rd.range_axis, rd_norm_db);
    set(ax1, 'YDir', 'normal');
    hold(ax1, 'on');
    plot(ax1, [snapshot.radar_meta.targets.vr], [snapshot.radar_meta.targets.range], ...
        'ro', 'MarkerSize', 10, 'LineWidth', 1.8, 'DisplayName', 'Ground Truth');
    plot(ax1, [snapshot.dets.vr_mps], [snapshot.dets.range_m], ...
        'g+', 'MarkerSize', 10, 'LineWidth', 1.8, 'DisplayName', 'CA-CFAR');
    ylim(ax1, [0, 120]);
    clim(ax1, [-60, 0]);
    colorbar(ax1);
    xlabel(ax1, 'Radial Velocity v_r [m/s]');
    ylabel(ax1, 'Range R [m]');
    title(ax1, sprintf('Range-Doppler & CFAR Snapshot (t = %.1f s)', snapshot.t));
    legend(ax1, 'Location', 'best');
    grid(ax1, 'on');
    hold(ax1, 'off');

    % Panel 2: Ego-frame lateral vs longitudinal localization & selection
    ax2 = subplot(2, 2, 2);
    plot(ax2, gt_x(1, :), gt_y(1, :), 'r-', 'LineWidth', 1.8, 'DisplayName', 'Cut-In Truth');
    hold(ax2, 'on');
    plot(ax2, gt_x(2, :), gt_y(2, :), 'k--', 'LineWidth', 1.4, 'DisplayName', 'Adjacent Truth');
    plot(ax2, lead_x, lead_y, 'b.', 'MarkerSize', 8, 'DisplayName', 'Selected Lead Track');
    yline(ax2,  0.5 * cfg.road.lane_width, 'g--', 'LineWidth', 1.1, 'DisplayName', 'Ego Lane (\pm1.75 m)');
    yline(ax2, -0.5 * cfg.road.lane_width, 'g--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    xlim(ax2, [-15, 95]);
    ylim(ax2, [-4.5, 4.5]);
    xlabel(ax2, 'Longitudinal Distance x_{rel} [m]');
    ylabel(ax2, 'Lateral Offset y_{rel} [m]');
    title(ax2, sprintf('MIMO Localization & Selection (Handover t=%.2fs)', metrics.t_cutin_acq_s));
    legend(ax2, 'Location', 'best');
    grid(ax2, 'on');
    hold(ax2, 'off');

    % Panel 3: Longitudinal velocity profile
    ax3 = subplot(2, 2, 3);
    plot(ax3, t_vec, ego_vx, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Ego Speed v_{ego}');
    hold(ax3, 'on');
    plot(ax3, t_vec, tgt1_vx, 'r--', 'LineWidth', 1.6, 'DisplayName', 'Cut-In Lead Speed');
    yline(ax3, cfg.ego.v_set, 'k:', 'LineWidth', 1.2, 'DisplayName', 'Cruise Set Speed');
    xline(ax3, metrics.t_cutin_acq_s, 'c-.', 'LineWidth', 1.2, 'DisplayName', 'Cut-In Handover');
    xlabel(ax3, 'Time t [s]');
    ylabel(ax3, 'Speed [m/s]');
    title(ax3, sprintf('ACC Speed Tracking (min=%.2f m/s, end=%.2f m/s)', ...
        metrics.min_ego_speed_mps, metrics.final_ego_speed_mps));
    legend(ax3, 'Location', 'best');
    grid(ax3, 'on');
    hold(ax3, 'off');

    % Panel 4: Longitudinal gap & commanded acceleration
    ax4 = subplot(2, 2, 4);
    yyaxis(ax4, 'left');
    plot(ax4, t_vec, gt_x(1, :), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Actual Gap x_{rel}');
    hold(ax4, 'on');
    plot(ax4, t_vec, d_desired, 'g--', 'LineWidth', 1.5, 'DisplayName', 'Desired Headway');
    ylabel(ax4, 'Gap [m]');
    ylim(ax4, [0, max(95, max(gt_x(1, :)) + 5)]);

    yyaxis(ax4, 'right');
    plot(ax4, t_vec, ego_ax, 'm-', 'LineWidth', 1.4, 'DisplayName', 'Commanded a_x');
    plot(ax4, t_vec(is_follow), ego_ax(is_follow), 'r.', 'MarkerSize', 6, 'DisplayName', 'Follow Mode');
    ylabel(ax4, 'Acceleration [m/s^2]');
    ylim(ax4, [cfg.acc.a_min - 0.5, cfg.acc.a_max + 0.5]);

    xlabel(ax4, 'Time t [s]');
    title(ax4, sprintf('Headway & Control (min gap=%.2f m, RMSE_x=%.3f m)', ...
        metrics.min_gap_m, metrics.rmse_x_m));
    legend(ax4, 'Location', 'best');
    grid(ax4, 'on');
    hold(ax4, 'off');

    drawnow;
end

function ensure_project_paths()
%ENSURE_PROJECT_PATHS Add all required repository source folders to MATLAB path.
    viz_dir = fileparts(mfilename('fullpath'));
    src_dir = fileparts(viz_dir);
    project_root = fileparts(src_dir);
    addpath( ...
        fullfile(project_root, 'config'), ...
        fullfile(project_root, 'scenarios'), ...
        fullfile(src_dir, 'env'), ...
        fullfile(src_dir, 'radar'), ...
        fullfile(src_dir, 'dsp'), ...
        fullfile(src_dir, 'aoa'), ...
        fullfile(src_dir, 'tracking'), ...
        fullfile(src_dir, 'selection'), ...
        fullfile(src_dir, 'control'), ...
        viz_dir ...
    );
end
