%LIVE_ROAD_VIEW Run the 8-stage 77 GHz MIMO FMCW radar ACC pipeline with live 2D road animation.
%   Executes the 45 s 5-phase highway scenario (double cut-in, lane-edge
%   drift, in-lane sway, high-speed overtake inside d_desired, and small-RCS
%   motorcycle) and renders a realistic 2D ego-frame driving view with:
%     - Display-only longitudinal camera surge/rocking driven by ax_cmd
%       (all radar/track/lead coordinates and HUD metrics stay physically exact)
%     - Realistic vehicle silhouettes (cars & motorcycle) with brake lights
%     - Scrolling lane stripes and roadside shoulder delineator posts
%     - Radar sensing envelope (range rings, R_max, FOV rays) & telemetry
%
%   Stages executed per frame:
%     1. Environment & vehicle kinematics (scenario_double_cut_in_hard_brake, step_environment)
%     2. 77 GHz MIMO FMCW IF signal generation (simulate_fmcw_frame)
%     3. 2D Range-Doppler FFT & CA-CFAR detection (process_range_doppler)
%     4. MIMO virtual array AoA estimation (estimate_aoa_mimo)
%     5. Multi-target EKF tracking (track_targets_kalman)
%     6. Ego-lane lead vehicle selection (select_lead_vehicle)
%     7. ACC longitudinal control (compute_acc_control)
%     8. Live 2D road + telemetry + cut-in & braking visualization

project_root = fileparts(mfilename('fullpath'));
if isempty(project_root)
    project_root = pwd;
end

addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'scenarios'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'src', 'dsp'), ...
    fullfile(project_root, 'src', 'aoa'), ...
    fullfile(project_root, 'src', 'tracking'), ...
    fullfile(project_root, 'src', 'selection'), ...
    fullfile(project_root, 'src', 'control'), ...
    fullfile(project_root, 'src', 'viz') ...
);

[env_state, cfg] = scenario_double_cut_in_hard_brake();
dt = cfg.sim.dt;
n_steps = round(cfg.sim.T_end / dt);
mps_to_kmh = 3.6;

% Exact parameters from cfg and Stage 2 / Stage 6 / Stage 7 modules
lw = cfg.road.lane_width;
num_lanes = cfg.road.num_lanes;
y_road_half = 0.5 * num_lanes * lw;

R_max_radar = cfg.radar.fs * cfg.radar.c / (2.0 * cfg.radar.S);
if isfield(cfg.radar, 'fov_deg')
    radar_fov_deg = cfg.radar.fov_deg;
else
    % Realistic +/-70 deg forward FOV avoids +/-90 deg ULA endfire mirror ambiguity
    radar_fov_deg = 140.0;
end
half_fov_deg = radar_fov_deg / 2.0;
half_fov_rad = deg2rad(half_fov_deg);
aoa_scan_lim = min(85.0, half_fov_deg + 5.0);

enter_hw = 0.48 * lw;      % select_lead_vehicle default lane_enter_half_width
exit_hw = 0.60 * lw;       % select_lead_vehicle default lane_exit_half_width
cut_in_max_y = 0.90 * lw;  % select_lead_vehicle default cut_in_max_y

d0 = cfg.acc.d0;
tau_h = cfg.acc.time_headway;

tracker_state = [];
selector_state = [];
acc_state = [];

% Road viewport + padding for display-only camera surge/rocking
x_limits = [-18, R_max_radar + 12];
y_limits = [-y_road_half - 2.6, y_road_half + 3.2];
cam_pad = 12.0;
x_bg = [x_limits(1) - cam_pad, x_limits(2) + cam_pad];
cam_shift_x = 0.0;

fig = figure('Name', 'Live Road View - 77 GHz MIMO FMCW Radar ACC', ...
    'Color', 'w', 'Position', [60, 60, 1280, 740]);

% --- Top Panel: 2D Ego-Frame Road & Radar Sensing Envelope ---
ax_road = subplot('Position', [0.06, 0.45, 0.90, 0.44]);
hold(ax_road, 'on');
grid(ax_road, 'on');
xlim(ax_road, x_limits);
ylim(ax_road, y_limits);
xlabel(ax_road, 'Longitudinal Distance x_m [m]');
ylabel(ax_road, 'Lateral Offset y_m [m]');

% Shoulder grass verges & asphalt road surface
patch(ax_road, [x_bg(1), x_bg(2), x_bg(2), x_bg(1)], ...
    [y_road_half, y_road_half, y_limits(2), y_limits(2)], ...
    [0.91, 0.95, 0.90], 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(ax_road, [x_bg(1), x_bg(2), x_bg(2), x_bg(1)], ...
    [y_limits(1), y_limits(1), -y_road_half, -y_road_half], ...
    [0.91, 0.95, 0.90], 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(ax_road, [x_bg(1), x_bg(2), x_bg(2), x_bg(1)], ...
    [-y_road_half, -y_road_half, y_road_half, y_road_half], ...
    [0.84, 0.86, 0.89], 'EdgeColor', 'none', 'HandleVisibility', 'off');

% Radar sensing zone wedge [0, R_max] x [-half_fov, +half_fov]
arc_thetas = linspace(-half_fov_rad, half_fov_rad, 181);
wedge_x = [0, R_max_radar * cos(arc_thetas), 0];
wedge_y = [0, R_max_radar * sin(arc_thetas), 0];
patch(ax_road, wedge_x, wedge_y, [0.76, 0.90, 1.00], ...
    'FaceAlpha', 0.28, 'EdgeColor', 'none', 'DisplayName', 'Radar Sensing Zone');

% Range rings (every 30 m) and max unambiguous detection range arc (R_max)
ring_radii = 30:30:(R_max_radar - 1);
for r_ring = ring_radii
    rx = r_ring * cos(arc_thetas);
    ry = r_ring * sin(arc_thetas);
    plot(ax_road, rx, ry, ':', 'Color', [0.38, 0.55, 0.72], ...
        'LineWidth', 0.9, 'HandleVisibility', 'off');
    if r_ring < R_max_radar
        x_lbl = sqrt(max(0, r_ring^2 - y_road_half^2));
        text(ax_road, x_lbl, -y_road_half - 0.65, sprintf('%d m', r_ring), ...
            'HorizontalAlignment', 'center', 'FontSize', 7.5, 'Color', [0.30, 0.45, 0.60]);
    end
end
plot(ax_road, R_max_radar * cos(arc_thetas), R_max_radar * sin(arc_thetas), ...
    '--', 'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.6, ...
    'DisplayName', sprintf('R_{max} = %.0f m', R_max_radar));
x_rmax_lbl = sqrt(max(0, R_max_radar^2 - y_road_half^2));
text(ax_road, x_rmax_lbl, -y_road_half - 0.65, sprintf('R_{max}=%.0f m', R_max_radar), ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold', ...
    'Color', [0.85, 0.33, 0.10]);

% Angular FOV boundary rays originating from ego at (0, 0)
fov_ray_len = R_max_radar;
plot(ax_road, [0, fov_ray_len * cos(half_fov_rad)], [0, fov_ray_len * sin(half_fov_rad)], ...
    '-.', 'Color', [0.00, 0.45, 0.74], 'LineWidth', 1.4, ...
    'DisplayName', sprintf('FOV (\\pm%.0f^\\circ)', half_fov_deg));
plot(ax_road, [0, fov_ray_len * cos(-half_fov_rad)], [0, fov_ray_len * sin(-half_fov_rad)], ...
    '-.', 'Color', [0.00, 0.45, 0.74], 'LineWidth', 1.4, 'HandleVisibility', 'off');
x_fov_lbl = min(15, y_road_half / max(tan(half_fov_rad), 1e-3)) + 1.0;
text(ax_road, x_fov_lbl, y_road_half + 0.55, sprintf('FOV \\pm%.0f^\\circ', half_fov_deg), ...
    'HorizontalAlignment', 'left', 'FontSize', 7.5, 'FontWeight', 'bold', ...
    'Color', [0.00, 0.45, 0.74]);

% Road outer shoulder lines & ego-lane selection corridor (+/- 0.48 * lane_width)
plot(ax_road, x_bg, [ y_road_half,  y_road_half], '-', 'Color', [0.22, 0.24, 0.28], 'LineWidth', 2.0, 'HandleVisibility', 'off');
plot(ax_road, x_bg, [-y_road_half, -y_road_half], '-', 'Color', [0.22, 0.24, 0.28], 'LineWidth', 2.0, 'HandleVisibility', 'off');
plot(ax_road, x_bg, [ enter_hw,  enter_hw], ':', 'Color', [0.10, 0.52, 0.10], ...
    'LineWidth', 1.1, 'DisplayName', sprintf('Ego-Lane Gate (\\pm%.2f m)', enter_hw));
plot(ax_road, x_bg, [-enter_hw, -enter_hw], ':', 'Color', [0.10, 0.52, 0.10], ...
    'LineWidth', 1.1, 'HandleVisibility', 'off');

% Scrolling lane dividers & roadside shoulder delineator posts
h_dashes = plot(ax_road, NaN, NaN, '-', 'Color', [0.97, 0.97, 0.97], ...
    'LineWidth', 1.8, 'HandleVisibility', 'off');
h_posts = plot(ax_road, NaN, NaN, 's', 'MarkerSize', 4.5, ...
    'MarkerFaceColor', [0.90, 0.50, 0.15], 'MarkerEdgeColor', [0.25, 0.25, 0.25], ...
    'LineStyle', 'none', 'HandleVisibility', 'off');

% Desired headway & ego-to-lead gap bar
h_gap_fill = patch(ax_road, [NaN, NaN, NaN, NaN], [-0.45, -0.45, 0.45, 0.45], ...
    [0.2, 0.75, 0.3], 'FaceAlpha', 0.24, 'EdgeColor', 'none', 'HandleVisibility', 'off');
h_headway = plot(ax_road, [NaN, NaN], [-0.5 * lw, 0.5 * lw], 'g--', ...
    'LineWidth', 2.0, 'DisplayName', 'Desired Headway d_{des}');
h_headway_lbl = text(ax_road, NaN, 0.5 * lw + 0.95, '', ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold', 'Color', [0.0, 0.48, 0.0]);
h_gap_warn = text(ax_road, NaN, 0.0, '', ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold', ...
    'Color', 'w', 'BackgroundColor', [0.85, 0.1, 0.1], 'Margin', 2, 'Visible', 'off');

% Realistic Ego vehicle silhouette at (0, 0) + windshield + headlights + brake lights
ego_len = env_state.ego.length;
ego_wid = env_state.ego.width;
h_ego_box = rectangle(ax_road, 'Position', [-0.5 * ego_len, -0.5 * ego_wid, ego_len, ego_wid], ...
    'Curvature', [0.24, 0.42], 'FaceColor', [0.14, 0.32, 0.58], 'EdgeColor', [0.05, 0.12, 0.25], 'LineWidth', 1.4);
rectangle(ax_road, 'Position', [-0.24 * ego_len, -0.37 * ego_wid, 0.46 * ego_len, 0.74 * ego_wid], ...
    'Curvature', [0.20, 0.35], 'FaceColor', [0.16, 0.22, 0.30], 'EdgeColor', [0.40, 0.55, 0.75], 'LineWidth', 0.8);
% Headlight beams / front pips
rectangle(ax_road, 'Position', [0.45 * ego_len,  0.22 * ego_wid, 0.35, 0.22 * ego_wid], ...
    'FaceColor', [1.0, 0.95, 0.65], 'EdgeColor', 'none');
rectangle(ax_road, 'Position', [0.45 * ego_len, -0.44 * ego_wid, 0.35, 0.22 * ego_wid], ...
    'FaceColor', [1.0, 0.95, 0.65], 'EdgeColor', 'none');
% Rear brake taillights (dim when cruising, bright glowing red when braking)
h_ego_brake_l = rectangle(ax_road, 'Position', [-0.52 * ego_len,  0.20 * ego_wid, 0.45, 0.24 * ego_wid], ...
    'FaceColor', [0.45, 0.08, 0.08], 'EdgeColor', 'none');
h_ego_brake_r = rectangle(ax_road, 'Position', [-0.52 * ego_len, -0.44 * ego_wid, 0.45, 0.24 * ego_wid], ...
    'FaceColor', [0.45, 0.08, 0.08], 'EdgeColor', 'none');
h_ego_brake_glow = patch(ax_road, [-0.52*ego_len, -0.52*ego_len-3.2, -0.52*ego_len-3.2, -0.52*ego_len], ...
    [-0.5*ego_wid, -0.8*ego_wid, 0.8*ego_wid, 0.5*ego_wid], ...
    [1.0, 0.15, 0.15], 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'Visible', 'off', 'HandleVisibility', 'off');

plot(ax_road, 0, 0, 'ks', 'MarkerSize', 5, 'MarkerFaceColor', 'y', 'DisplayName', 'Ego (0, 0)');
text(ax_road, 0, -0.5 * ego_wid - 0.6, 'EGO', ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8.5, 'Color', [0.1, 0.2, 0.4]);
h_ego_speed = text(ax_road, 0, 0.5 * ego_wid + 0.95, '', ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8.0, ...
    'Color', [0.05, 0.15, 0.45], 'BackgroundColor', [0.95, 0.97, 1.0], ...
    'EdgeColor', [0.7, 0.8, 0.95], 'Margin', 2);
h_brake_badge = text(ax_road, 0, 0.5 * ego_wid + 2.45, '', ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8.0, ...
    'Color', 'w', 'BackgroundColor', [0.85, 0.1, 0.1], 'Margin', 2, 'Visible', 'off');

% Subtle radar tracking / lead / cut-in overlay markers
h_tracks = plot(ax_road, NaN, NaN, 'c+', 'MarkerSize', 7, 'LineWidth', 1.4, 'DisplayName', 'Radar Track Lock');
h_coasted = plot(ax_road, NaN, NaN, 'co', 'MarkerSize', 7, 'LineWidth', 1.2, 'HandleVisibility', 'off');
h_lead = plot(ax_road, NaN, NaN, 'rp', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Selected Lead');
h_lead_box = rectangle(ax_road, 'Position', [0, 0, 5.2, 2.3], ...
    'Curvature', [0.15, 0.25], 'EdgeColor', 'r', 'LineWidth', 2.0, 'Visible', 'off');
h_cutin_pt = plot(ax_road, NaN, NaN, 'md', 'MarkerSize', 9, ...
    'MarkerFaceColor', 'm', 'LineWidth', 1.3, 'DisplayName', 'Cut-In Transition');

legend(ax_road, 'Location', 'northeast', 'NumColumns', 2, 'FontSize', 7.3, 'AutoUpdate', 'off');
h_title = title(ax_road, '', 'FontSize', 11);

% Clean HUD banner above road axes
h_hud = annotation(fig, 'textbox', [0.06, 0.915, 0.90, 0.065], ...
    'String', 'Initializing...', 'Interpreter', 'none', ...
    'FontName', 'Consolas', 'FontSize', 8.8, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'BackgroundColor', [0.96, 0.97, 0.99], 'EdgeColor', [0.65, 0.72, 0.82]);

% --- Bottom-Left Panel: Lateral Offset y_m(t) & Cut-In Transition ---
ax_lat = subplot('Position', [0.06, 0.08, 0.42, 0.28]);
hold(ax_lat, 'on');
grid(ax_lat, 'on');
xlim(ax_lat, [0, cfg.sim.T_end]);
ylim(ax_lat, [-y_road_half - 0.5, y_road_half + 0.5]);
xlabel(ax_lat, 'Time t [s]');
ylabel(ax_lat, 'Lateral Offset y_m [m]');
title(ax_lat, 'Target Lateral Offset & Ego-Lane Cut-In Thresholds');
yline(ax_lat,  enter_hw, 'g--', 'LineWidth', 1.2, 'DisplayName', sprintf('Enter (\\pm%.2f m)', enter_hw));
yline(ax_lat, -enter_hw, 'g--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(ax_lat,  exit_hw,  'b:',  'LineWidth', 1.0, 'DisplayName', sprintf('Exit Hyst (\\pm%.2f m)', exit_hw));
yline(ax_lat, -exit_hw,  'b:',  'LineWidth', 1.0, 'HandleVisibility', 'off');
yline(ax_lat,  cut_in_max_y, 'm:', 'LineWidth', 1.0, 'DisplayName', sprintf('Cut-In Watch (\\pm%.2f m)', cut_in_max_y));
yline(ax_lat, -cut_in_max_y, 'm:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
h_lat_cutin = plot(ax_lat, NaN, NaN, 'md', 'MarkerSize', 9, ...
    'MarkerFaceColor', 'm', 'DisplayName', 'Cut-In Handover');
legend(ax_lat, 'Location', 'northeast', 'NumColumns', 2, 'FontSize', 7.2, 'AutoUpdate', 'off');

% --- Bottom-Right Panel: Ego/Lead Speed [km/h], ACC Acceleration & Braking Onset ---
ax_acc = subplot('Position', [0.55, 0.08, 0.41, 0.28]);
hold(ax_acc, 'on');
grid(ax_acc, 'on');
xlim(ax_acc, [0, cfg.sim.T_end]);
xlabel(ax_acc, 'Time t [s]');
title(ax_acc, 'Speed [km/h], Accel [m/s^2 & km/h/s] & Braking Onset');

yyaxis(ax_acc, 'left');
ylim(ax_acc, [48, 118]);
ylabel(ax_acc, 'Speed [km/h]');
h_v_ego = plot(ax_acc, NaN, NaN, 'b-', 'LineWidth', 1.8, 'DisplayName', 'v_{ego}');
h_v_lead = plot(ax_acc, NaN, NaN, 'r--', 'LineWidth', 1.5, 'DisplayName', 'v_{lead}');
yline(ax_acc, cfg.ego.v_set * mps_to_kmh, 'k:', 'LineWidth', 1.0, 'DisplayName', 'v_{set}');

yyaxis(ax_acc, 'right');
ylim(ax_acc, [cfg.acc.a_min - 0.5, cfg.acc.a_max + 0.5]);
ylabel(ax_acc, 'a_x [m/s^2] (x3.6 = km/h/s)');
yline(ax_acc, 0, '-', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 0.8, 'HandleVisibility', 'off');
h_ax_line = plot(ax_acc, NaN, NaN, 'm-', 'LineWidth', 1.5, 'DisplayName', 'a_x cmd');
h_brake_pts = plot(ax_acc, NaN, NaN, 'rv', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'r', 'DisplayName', 'Braking Onset');
h_follow_pts = plot(ax_acc, NaN, NaN, 'g^', 'MarkerSize', 6, ...
    'MarkerFaceColor', 'g', 'DisplayName', 'Follow Onset');
legend(ax_acc, 'Location', 'southwest', 'NumColumns', 2, 'FontSize', 7.2, 'AutoUpdate', 'off');

% Persistent history buffers
t_hist = nan(1, n_steps);
v_ego_kmh_hist = nan(1, n_steps);
v_lead_kmh_hist = nan(1, n_steps);
ax_hist = nan(1, n_steps);
brake_onset_t = [];
brake_onset_a = [];
follow_onset_t = [];

track_hist = struct('id', {}, 't', {}, 'x', {}, 'y', {}, 'h_trail', {}, 'h_lat', {});
track_palette = [0.00, 0.45, 0.74; 0.85, 0.33, 0.10; 0.49, 0.18, 0.56; 0.47, 0.67, 0.19];

cutin_marker_x = [];
cutin_marker_y = [];
cutin_marker_t = [];
cutin_recorded_ids = [];

prev_ax_cmd = 0.0;
prev_mode = 'cruise';

dash_period = 12.0;
dash_len = 5.0;
post_period = 25.0;
lane_dividers = ((-num_lanes/2 + 1):(num_lanes/2 - 1)) * lw;
dyn_handles = gobjects(0);

for k = 1:n_steps
    if ~ishghandle(fig)
        break;
    end

    % Stage 2: 77 GHz MIMO FMCW IF signal cube
    [iq, ~] = simulate_fmcw_frame(env_state, cfg, fov_deg=radar_fov_deg);

    % Stage 3: 2D Range-Doppler FFT & CA-CFAR detections
    [rd_dets, ~] = process_range_doppler(iq, cfg);

    % Stage 4: MIMO virtual array AoA estimation (bounded away from +/-90 endfire)
    [aoa_targets, ~] = estimate_aoa_mimo(rd_dets, cfg, ...
        angle_limits_deg=[-aoa_scan_lim, aoa_scan_lim]);

    % Stage 5: Multi-target EKF tracking (ego longitudinal acceleration compensated)
    [tracks, tracker_state, ~] = track_targets_kalman( ...
        tracker_state, aoa_targets, dt, cfg, ego_ax=env_state.ego.ax);

    % Stage 6: Ego-lane target selection (CIPV + cut-in handover)
    [lead, selector_state, sel_info] = select_lead_vehicle(tracks, selector_state, cfg);

    % Stage 7: ACC longitudinal acceleration command
    [ax_cmd, acc_state, acc_info] = compute_acc_control(env_state.ego, lead, acc_state, cfg);

    % --- Stage 8: Live Visualization, Display-Only Camera Surge & Vehicle Look ---
    v_ego = env_state.ego.vx;
    v_ego_kmh = v_ego * mps_to_kmh;
    ax_kmhs = ax_cmd * mps_to_kmh;
    has_lead = sel_info.has_lead && isstruct(lead) && ~isempty(lead);

    % Smooth display-only camera offset: braking shifts view forward (Ego rocks back);
    % accelerating shifts view rearward (Ego surges forward).
    cam_target_x = max(-3.0, min(5.0, -1.0 * ax_cmd));
    cam_shift_x = cam_shift_x + min(1.0, dt / 0.22) * (cam_target_x - cam_shift_x);
    cur_xlim = x_limits + cam_shift_x;
    set(ax_road, 'XLim', cur_xlim);

    is_braking = (ax_cmd < -0.15);
    is_hard_brake = has_lead && ((ax_cmd <= 0.6 * cfg.acc.a_min) || ...
        (acc_info.d_error < -4.0 && ax_cmd < -2.0));
    is_brake_onset = is_braking && (prev_ax_cmd >= -0.15);
    is_follow_onset = strcmp(acc_info.mode, 'follow') && ~strcmp(prev_mode, 'follow');
    if is_brake_onset
        brake_onset_t(end + 1) = env_state.t; %#ok<AGROW>
        brake_onset_a(end + 1) = ax_cmd; %#ok<AGROW>
    end
    if is_follow_onset
        follow_onset_t(end + 1) = env_state.t; %#ok<AGROW>
    end

    t_hist(k) = env_state.t;
    v_ego_kmh_hist(k) = v_ego_kmh;
    ax_hist(k) = ax_cmd;
    if has_lead
        v_lead_kmh = (v_ego + lead.vx_mps) * mps_to_kmh;
        v_lead_kmh_hist(k) = v_lead_kmh;
        d_des_vis = acc_info.d_desired;
    else
        v_lead_kmh = NaN;
        d_des_vis = d0 + tau_h * max(v_ego, 0.0);
    end

    % Clear transient per-frame vehicle/text objects
    if ~isempty(dyn_handles)
        delete(dyn_handles(ishghandle(dyn_handles)));
        dyn_handles = gobjects(0);
    end

    % Update scrolling white dashed lane dividers & roadside shoulder posts
    dash_phase = mod(-env_state.ego.x, dash_period);
    x_dash_starts = (cur_xlim(1) - dash_period + dash_phase) : dash_period : cur_xlim(2);
    x_seg = [];
    y_seg = [];
    for y_div = lane_dividers
        for xs = x_dash_starts
            x0 = max(cur_xlim(1), xs);
            x1 = min(cur_xlim(2), xs + dash_len);
            if x1 > x0
                x_seg = [x_seg, x0, x1, NaN]; %#ok<AGROW>
                y_seg = [y_seg, y_div, y_div, NaN]; %#ok<AGROW>
            end
        end
    end
    set(h_dashes, 'XData', x_seg, 'YData', y_seg);

    post_phase = mod(-env_state.ego.x, post_period);
    x_posts = (cur_xlim(1) - post_period + post_phase) : post_period : cur_xlim(2);
    x_posts = x_posts(x_posts >= cur_xlim(1) & x_posts <= cur_xlim(2));
    set(h_posts, 'XData', [x_posts, x_posts], ...
        'YData', [repmat(y_road_half + 0.85, 1, numel(x_posts)), repmat(-y_road_half - 0.85, 1, numel(x_posts))]);

    % Draw realistic vehicle silhouettes from env_state.targets (with headlights & brake lights)
    n_in_zone = 0;
    n_tgt = numel(env_state.targets);
    gt_x_rel = zeros(1, n_tgt);
    gt_y_rel = zeros(1, n_tgt);
    gt_is_moto = false(1, n_tgt);
    cos_psi = cos(env_state.ego.psi);
    sin_psi = sin(env_state.ego.psi);
    for j = 1:n_tgt
        tgt = env_state.targets(j);
        dx = tgt.x - env_state.ego.x;
        dy = tgt.y - env_state.ego.y;
        x_rel =  dx * cos_psi + dy * sin_psi;
        y_rel = -dx * sin_psi + dy * cos_psi;
        gt_x_rel(j) = x_rel;
        gt_y_rel(j) = y_rel;
        gt_is_moto(j) = (tgt.width < 1.2) || (tgt.rcs_dbsm <= 2.0);

        r_gt = hypot(x_rel, y_rel);
        th_gt = atan2(y_rel, x_rel);
        in_zone = (r_gt > 1e-3) && (r_gt <= R_max_radar) && (abs(th_gt) <= half_fov_rad);
        if in_zone
            n_in_zone = n_in_zone + 1;
        end

        tgt_braking = (tgt.ax < -0.25);
        if gt_is_moto(j)
            if in_zone
                body_col = [0.92, 0.62, 0.15];
                edge_col = [0.45, 0.22, 0.02];
            else
                body_col = [0.75, 0.75, 0.75];
                edge_col = [0.40, 0.40, 0.40];
            end
            % Motorcycle chassis + windscreen + rider helmet + brake light
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.5*tgt.length, y_rel - 0.5*tgt.width, tgt.length, tgt.width], ...
                'Curvature', [0.55, 0.85], 'FaceColor', body_col, 'EdgeColor', edge_col, 'LineWidth', 1.2); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.15*tgt.length, y_rel - 0.34*tgt.width, 0.45*tgt.length, 0.68*tgt.width], ...
                'Curvature', [0.9, 0.9], 'FaceColor', [0.22, 0.24, 0.28], 'EdgeColor', 'none'); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel + 0.42*tgt.length, y_rel - 0.18*tgt.width, 0.28, 0.36*tgt.width], ...
                'FaceColor', [1.0, 0.95, 0.65], 'EdgeColor', 'none'); %#ok<AGROW>
            if tgt_braking
                brake_col = [1.0, 0.08, 0.08];
            else
                brake_col = [0.45, 0.08, 0.08];
            end
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.53*tgt.length, y_rel - 0.20*tgt.width, 0.30, 0.40*tgt.width], ...
                'FaceColor', brake_col, 'EdgeColor', 'none'); %#ok<AGROW>
            gt_tag_prefix = sprintf('MOTO %d', tgt.id);
        else
            if in_zone
                if tgt.id == 1
                    body_col = [0.85, 0.42, 0.18];
                else
                    body_col = [0.24, 0.52, 0.78];
                end
                edge_col = [0.10, 0.18, 0.28];
                line_st = '-';
            else
                body_col = [0.70, 0.72, 0.75];
                edge_col = [0.35, 0.35, 0.35];
                line_st = '--';
            end
            % Car/SUV chassis + cabin glass + headlights + brake lights
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.5*tgt.length, y_rel - 0.5*tgt.width, tgt.length, tgt.width], ...
                'Curvature', [0.24, 0.42], 'FaceColor', body_col, 'EdgeColor', edge_col, ...
                'LineStyle', line_st, 'LineWidth', 1.2); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.24*tgt.length, y_rel - 0.37*tgt.width, 0.46*tgt.length, 0.74*tgt.width], ...
                'Curvature', [0.20, 0.35], 'FaceColor', [0.16, 0.22, 0.30], 'EdgeColor', 'none'); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel + 0.45*tgt.length, y_rel + 0.20*tgt.width, 0.32, 0.22*tgt.width], ...
                'FaceColor', [1.0, 0.95, 0.65], 'EdgeColor', 'none'); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel + 0.45*tgt.length, y_rel - 0.42*tgt.width, 0.32, 0.22*tgt.width], ...
                'FaceColor', [1.0, 0.95, 0.65], 'EdgeColor', 'none'); %#ok<AGROW>
            if tgt_braking
                brake_col = [1.0, 0.05, 0.05];
            else
                brake_col = [0.45, 0.08, 0.08];
            end
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.52*tgt.length, y_rel + 0.18*tgt.width, 0.38, 0.24*tgt.width], ...
                'FaceColor', brake_col, 'EdgeColor', 'none'); %#ok<AGROW>
            dyn_handles(end + 1) = rectangle(ax_road, ...
                'Position', [x_rel - 0.52*tgt.length, y_rel - 0.42*tgt.width, 0.38, 0.24*tgt.width], ...
                'FaceColor', brake_col, 'EdgeColor', 'none'); %#ok<AGROW>
            gt_tag_prefix = sprintf('Tgt %d', tgt.id);
        end

        if ~in_zone && x_rel >= cur_xlim(1) - 1.0 && x_rel <= cur_xlim(2) + 1.0
            x_out_lbl = min(max(x_rel, cur_xlim(1) + 11.0), cur_xlim(2) - 11.0);
            dyn_handles(end + 1) = text(ax_road, x_out_lbl, y_rel - 0.5 * tgt.width - 0.65, ...
                sprintf('%s (%.1f km/h) [OUT OF ZONE]', gt_tag_prefix, tgt.vx * mps_to_kmh), ...
                'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontWeight', 'bold', ...
                'Color', [0.3, 0.3, 0.3]); %#ok<AGROW>
        end
    end

    % Desired headway line & spacing gap bar
    set(h_headway, 'XData', [d_des_vis, d_des_vis]);
    set(h_headway_lbl, 'Position', [d_des_vis, 0.5 * lw + 0.95, 0], ...
        'String', sprintf('d_{des}=%.1f m', d_des_vis));
    is_fast_overtake_gap = has_lead && (lead.x_m < (d_des_vis - 0.5)) && (v_lead_kmh > v_ego_kmh + 3.0);
    if has_lead
        if is_fast_overtake_gap
            gap_col = [0.95, 0.45, 0.05];
            x_warn = min(max(0.5 * lead.x_m, 16.0), max(16.0, lead.x_m - 4.0));
            set(h_gap_warn, 'Position', [x_warn, -0.75, 0], ...
                'String', sprintf('OVERTAKE INSIDE d_{des}: gap=%.1fm < %.1fm', lead.x_m, d_des_vis), ...
                'BackgroundColor', [0.85, 0.35, 0.0], 'Visible', 'on');
        elseif lead.x_m < (d_des_vis - 0.5)
            gap_col = [0.92, 0.15, 0.15];
            x_warn = min(max(0.5 * lead.x_m, 14.0), max(14.0, lead.x_m - 4.0));
            set(h_gap_warn, 'Position', [x_warn, -0.75, 0], ...
                'String', sprintf('GAP %.1fm < d_{des} (%.1fm)', lead.x_m, d_des_vis), ...
                'BackgroundColor', [0.85, 0.1, 0.1], 'Visible', 'on');
        elseif is_braking
            gap_col = [0.95, 0.60, 0.10];
            set(h_gap_warn, 'Visible', 'off');
        else
            gap_col = [0.20, 0.75, 0.30];
            set(h_gap_warn, 'Visible', 'off');
        end
        set(h_gap_fill, 'XData', [0, lead.x_m, lead.x_m, 0], 'FaceColor', gap_col);
    else
        set(h_gap_fill, 'XData', [NaN, NaN, NaN, NaN]);
        set(h_gap_warn, 'Visible', 'off');
    end

    % Speed + acceleration rate label directly above EGO & realistic brake-light glow
    set(h_ego_speed, 'String', sprintf('%.1f km/h | %s\n%+.2f m/s^2 (%+.1f km/h/s)', ...
        v_ego_kmh, upper(acc_info.mode), ax_cmd, ax_kmhs));
    if is_hard_brake
        set(h_ego_brake_l, 'FaceColor', [1.0, 0.05, 0.05]);
        set(h_ego_brake_r, 'FaceColor', [1.0, 0.05, 0.05]);
        set(h_ego_brake_glow, 'Visible', 'on', 'FaceAlpha', 0.45);
        set(h_brake_badge, 'Visible', 'on', ...
            'String', sprintf('HARD BRAKE: %.2f m/s^2 (%.1f km/h/s)', ax_cmd, ax_kmhs), ...
            'BackgroundColor', [0.75, 0.0, 0.0]);
        set(h_ego_box, 'EdgeColor', 'r', 'LineWidth', 2.0);
    elseif is_braking
        set(h_ego_brake_l, 'FaceColor', [1.0, 0.12, 0.12]);
        set(h_ego_brake_r, 'FaceColor', [1.0, 0.12, 0.12]);
        set(h_ego_brake_glow, 'Visible', 'on', 'FaceAlpha', 0.28);
        set(h_brake_badge, 'Visible', 'on', ...
            'String', sprintf('BRAKING: %.2f m/s^2 (%.1f km/h/s)', ax_cmd, ax_kmhs), ...
            'BackgroundColor', [0.88, 0.25, 0.10]);
        set(h_ego_box, 'EdgeColor', 'r', 'LineWidth', 1.8);
    else
        set(h_ego_brake_l, 'FaceColor', [0.45, 0.08, 0.08]);
        set(h_ego_brake_r, 'FaceColor', [0.45, 0.08, 0.08]);
        set(h_ego_brake_glow, 'Visible', 'off');
        set(h_brake_badge, 'Visible', 'off');
        set(h_ego_box, 'EdgeColor', [0.05, 0.12, 0.25], 'LineWidth', 1.4);
    end

    % Confirmed tracked targets, trajectory trails, & lateral offset history
    active_x = []; active_y = [];
    coast_x = []; coast_y = [];
    for i = 1:numel(tracks)
        trk = tracks(i);
        r_trk = trk.range_m;
        th_trk = trk.theta_rad;
        trk_in_zone = (r_trk <= R_max_radar) && (abs(th_trk) <= half_fov_rad);

        [~, near_gt] = min(hypot(gt_x_rel - trk.x_m, gt_y_rel - trk.y_m));
        if ~isempty(near_gt) && gt_is_moto(near_gt)
            box_w = env_state.targets(near_gt).width;
            class_tag = 'MOTO ';
        else
            box_w = 1.8;
            class_tag = '';
        end

        if trk.is_coasted
            coast_x(end + 1) = trk.x_m; %#ok<AGROW>
            coast_y(end + 1) = trk.y_m; %#ok<AGROW>
        else
            active_x(end + 1) = trk.x_m; %#ok<AGROW>
            active_y(end + 1) = trk.y_m; %#ok<AGROW>
        end

        hist_idx = find([track_hist.id] == trk.id, 1);
        if isempty(hist_idx)
            c_idx = mod(trk.id - 1, size(track_palette, 1)) + 1;
            col = track_palette(c_idx, :);
            h_tr = plot(ax_road, trk.x_m, trk.y_m, '-', 'Color', col, ...
                'LineWidth', 1.3, 'HandleVisibility', 'off');
            h_lt = plot(ax_lat, env_state.t, trk.y_m, '-', 'Color', col, ...
                'LineWidth', 1.6, 'DisplayName', sprintf('%sID %d', class_tag, trk.id));
            track_hist(end + 1) = struct( ... %#ok<AGROW>
                'id', trk.id, 't', env_state.t, 'x', trk.x_m, 'y', trk.y_m, ...
                'h_trail', h_tr, 'h_lat', h_lt);
            legend(ax_lat, 'Location', 'northeast', 'NumColumns', 2, 'FontSize', 7.2);
        else
            track_hist(hist_idx).t(end + 1) = env_state.t;
            track_hist(hist_idx).x(end + 1) = trk.x_m;
            track_hist(hist_idx).y(end + 1) = trk.y_m;
            set(track_hist(hist_idx).h_trail, ...
                'XData', track_hist(hist_idx).x, 'YData', track_hist(hist_idx).y);
            set(track_hist(hist_idx).h_lat, ...
                'XData', track_hist(hist_idx).t, 'YData', track_hist(hist_idx).y);
        end

        if trk.is_coasted
            zone_tag = 'COAST';
        elseif trk_in_zone
            zone_tag = 'IN';
        else
            zone_tag = 'OUT';
        end
        trk_speed_kmh = (v_ego + trk.vx_mps) * mps_to_kmh;
        lbl = sprintf('%sID %d | %.1f km/h | %.0fdB [%s]', ...
            class_tag, trk.id, trk_speed_kmh, trk.snr_db, zone_tag);
        dyn_handles(end + 1) = text(ax_road, trk.x_m, trk.y_m + 0.5 * box_w + 0.55, lbl, ...
            'HorizontalAlignment', 'center', 'FontSize', 7.8, 'Color', [0, 0.22, 0.55]); %#ok<AGROW>
    end
    set(h_tracks, 'XData', active_x, 'YData', active_y);
    set(h_coasted, 'XData', coast_x, 'YData', coast_y);

    % Selected lead & exact cut-in transition visualization
    is_close_cutin = false;
    is_overtake_cutin = false;
    if has_lead
        [~, near_lead_gt] = min(hypot(gt_x_rel - lead.x_m, gt_y_rel - lead.y_m));
        if ~isempty(near_lead_gt) && gt_is_moto(near_lead_gt)
            lead_l = env_state.targets(near_lead_gt).length + 0.5;
            lead_w = env_state.targets(near_lead_gt).width + 0.45;
            lead_prefix = 'MOTO ';
        else
            lead_l = 5.2;
            lead_w = 2.3;
            lead_prefix = '';
        end

        set(h_lead, 'XData', lead.x_m, 'YData', lead.y_m);
        set(h_lead_box, 'Position', [lead.x_m - 0.5 * lead_l, lead.y_m - 0.5 * lead_w, lead_l, lead_w], ...
            'Visible', 'on');

        is_cutin_now = lead.is_cut_in || strcmp(lead.selection_reason, 'cut_in_predicted');
        if is_cutin_now && ~ismember(lead.id, cutin_recorded_ids)
            cutin_recorded_ids(end + 1) = lead.id; %#ok<AGROW>
            cutin_marker_x(end + 1) = lead.x_m; %#ok<AGROW>
            cutin_marker_y(end + 1) = lead.y_m; %#ok<AGROW>
            cutin_marker_t(end + 1) = env_state.t; %#ok<AGROW>
            set(h_cutin_pt, 'XData', cutin_marker_x, 'YData', cutin_marker_y);
            set(h_lat_cutin, 'XData', cutin_marker_t, 'YData', cutin_marker_y);
        end

        is_overtake_cutin = (lead.x_m < acc_info.d_desired) && (v_lead_kmh > v_ego_kmh + 3.0) && ...
            (is_cutin_now || ismember(lead.id, cutin_recorded_ids) || (abs(lead.vy_mps) >= 0.35 && lead.y_m * lead.vy_mps < 0));
        is_close_cutin = ~is_overtake_cutin && (lead.x_m < acc_info.d_desired) && ...
            (is_cutin_now || (abs(lead.vy_mps) >= 0.35 && lead.y_m * lead.vy_mps < 0) || is_hard_brake);

        if is_overtake_cutin
            lead_tag = sprintf('OVERTAKE CUT-IN INSIDE d_{des} | %sID %d', lead_prefix, lead.id);
            tag_bg = [0.85, 0.35, 0.0];
            tag_fg = 'w';
        elseif is_close_cutin
            lead_tag = sprintf('CLOSE CUT-IN / HARD BRAKE | %sID %d', lead_prefix, lead.id);
            tag_bg = [0.80, 0.0, 0.0];
            tag_fg = 'w';
        elseif is_cutin_now || (abs(lead.vy_mps) >= 0.40 && lead.y_m * lead.vy_mps < 0)
            lead_tag = sprintf('CUT-IN | %sLEAD ID %d', lead_prefix, lead.id);
            tag_bg = [0.85, 0.0, 0.55];
            tag_fg = 'w';
        else
            lead_tag = sprintf('%sLEAD ID %d', lead_prefix, lead.id);
            tag_bg = 'none';
            tag_fg = 'r';
        end
        dyn_handles(end + 1) = text(ax_road, lead.x_m, lead.y_m - 0.5 * lead_w - 0.65, lead_tag, ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8.3, ...
            'Color', tag_fg, 'BackgroundColor', tag_bg, 'Margin', 2); %#ok<AGROW>
    else
        set(h_lead, 'XData', NaN, 'YData', NaN);
        set(h_lead_box, 'Visible', 'off');
    end

    % Keep recorded cut-in transition callouts visible
    for c_i = 1:numel(cutin_marker_x)
        if ~isnan(cutin_marker_x(c_i))
            if cutin_marker_y(c_i) >= 0
                lbl_y = cutin_marker_y(c_i) + 2.1;
            else
                lbl_y = cutin_marker_y(c_i) - 1.65;
            end
            dyn_handles(end + 1) = text(ax_road, cutin_marker_x(c_i), lbl_y, ...
                sprintf('CUT-IN @ t=%.2fs', cutin_marker_t(c_i)), ...
                'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 7.8, ...
                'Color', [0.65, 0.0, 0.45]); %#ok<AGROW>
        end
    end

    % Update bottom-right speed [km/h] & acceleration plot
    set(h_v_ego, 'XData', t_hist(1:k), 'YData', v_ego_kmh_hist(1:k));
    set(h_v_lead, 'XData', t_hist(1:k), 'YData', v_lead_kmh_hist(1:k));
    set(h_ax_line, 'XData', t_hist(1:k), 'YData', ax_hist(1:k));
    if ~isempty(brake_onset_t)
        set(h_brake_pts, 'XData', brake_onset_t, 'YData', brake_onset_a);
    end
    if ~isempty(follow_onset_t)
        set(h_follow_pts, 'XData', follow_onset_t, 'YData', zeros(size(follow_onset_t)));
    end

    % Build HUD string with speeds in km/h and accel in m/s^2 + km/h/s
    if has_lead
        if isfinite(acc_info.ttc_s)
            ttc_str = sprintf('%.1fs', acc_info.ttc_s);
        else
            ttc_str = 'inf';
        end
        if is_overtake_cutin
            event_tag = ' [OVERTAKE CUT-IN INSIDE d_des]';
        elseif is_close_cutin
            event_tag = ' [CLOSE CUT-IN / HARD BRAKE]';
        else
            event_tag = '';
        end
        hud_str = sprintf( ...
            ['t=%5.2fs | v_ego=%5.1f km/h | v_lead=%5.1f km/h | gap=%5.1fm | d_des=%5.1fm | ' ...
             'ax=%+5.2f m/s^2 (%+5.1f km/h/s) | %s (ID %d) | TTC=%s%s'], ...
            env_state.t, v_ego_kmh, v_lead_kmh, lead.x_m, acc_info.d_desired, ...
            ax_cmd, ax_kmhs, upper(acc_info.mode), lead.id, ttc_str, event_tag);
    else
        hud_str = sprintf( ...
            ['t=%5.2fs | v_ego=%5.1f km/h | v_lead=  --   | gap= --  | d_des=%5.1fm | ' ...
             'ax=%+5.2f m/s^2 (%+5.1f km/h/s) | %s (No Lead) | TTC= --'], ...
            env_state.t, v_ego_kmh, d_des_vis, ax_cmd, ax_kmhs, upper(acc_info.mode));
    end

    if is_overtake_cutin
        set(h_hud, 'String', hud_str, 'BackgroundColor', [1.0, 0.93, 0.85], 'EdgeColor', [0.85, 0.35, 0.0]);
    elseif is_hard_brake || is_close_cutin
        set(h_hud, 'String', hud_str, 'BackgroundColor', [1.0, 0.88, 0.88], 'EdgeColor', [0.85, 0.0, 0.0]);
    elseif is_braking
        set(h_hud, 'String', hud_str, 'BackgroundColor', [1.0, 0.94, 0.90], 'EdgeColor', [0.85, 0.3, 0.1]);
    elseif strcmp(acc_info.mode, 'follow')
        set(h_hud, 'String', hud_str, 'BackgroundColor', [0.94, 0.99, 0.94], 'EdgeColor', [0.2, 0.65, 0.2]);
    else
        set(h_hud, 'String', hud_str, 'BackgroundColor', [0.96, 0.97, 0.99], 'EdgeColor', [0.65, 0.72, 0.82]);
    end

    set(h_title, 'String', sprintf( ...
        '77 GHz MIMO FMCW Radar ACC — Frame %d/%d | Sensing Zone: %d/%d Targets | Confirmed Tracks: %d', ...
        k, n_steps, n_in_zone, n_tgt, numel(tracks)));

    prev_ax_cmd = ax_cmd;
    prev_mode = acc_info.mode;

    drawnow limitrate;
    pause(0.001);

    % Advance Stage 1 environment with closed-loop ACC command
    env_state = step_environment(env_state, dt, ax_cmd);
end
