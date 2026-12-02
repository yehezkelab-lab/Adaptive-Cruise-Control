%TEST_STAGE5_TRACKING Verify Kalman prediction/update, gated association, coasting, and track life cycle.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'src', 'dsp'), ...
    fullfile(project_root, 'src', 'aoa'), ...
    fullfile(project_root, 'src', 'tracking'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
dt = cfg.sim.dt;

%% Test 1: Track life cycle (Initiation, Confirmation, Coasting, Re-acquisition, Deletion, Clutter)
trk_state = [];
x_true = 60.0;
vx_true = -5.0;
y_true = 0.0;

make_meas = @(xm, ym, vrm) struct( ...
    'range_m', hypot(xm, ym), ...
    'theta_rad', atan2(ym, xm), ...
    'vr_mps', (xm * vrm) / max(hypot(xm, ym), 1e-3), ...
    'x_m', xm, 'y_m', ym, 'snr_db', 55.0 ...
);

% Frame 1: real target + 1-frame clutter outlier
m1 = [make_meas(x_true, y_true, vx_true), make_meas(30.0, 6.0, -2.0)];
[conf, trk_state, info1] = track_targets_kalman(trk_state, m1, dt, cfg);
assert(isempty(conf), 'Frame 1 should not confirm tracks yet.');
assert(info1.num_tentative == 2, 'Expected 2 tentative tracks on frame 1.');
assert(numel(info1.initiated_ids) == 2, 'Expected 2 initiated IDs on frame 1.');

% Frame 2: real target only (clutter misses once)
x_true = x_true + vx_true * dt;
[conf, trk_state, info2] = track_targets_kalman(trk_state, make_meas(x_true, y_true, vx_true), dt, cfg);
assert(isempty(conf), 'Frame 2 should still be tentative (2/3 hits).');
assert(info2.num_tentative == 2, 'Clutter should still coast for 1 miss before deletion.');

% Frame 3: real target hits 3rd time -> confirmed; clutter misses 2nd time -> deleted
x_true = x_true + vx_true * dt;
[conf, trk_state, info3] = track_targets_kalman(trk_state, make_meas(x_true, y_true, vx_true), dt, cfg);
assert(numel(conf) == 1, 'Expected exactly 1 confirmed track on frame 3.');
assert(numel(info3.confirmed_ids) == 1 && info3.confirmed_ids(1) == conf.id, ...
    'Expected confirmation event ID match.');
assert(numel(info3.deleted_ids) == 1, 'Expected clutter track deletion on frame 3.');
real_id = conf.id;

% Frames 4..6: 3 missed detections -> coasting without deletion (max_misses = 5)
for miss_k = 1:3
    x_true = x_true + vx_true * dt;
    [conf, trk_state, ~] = track_targets_kalman(trk_state, struct([]), dt, cfg);
    assert(numel(conf) == 1 && conf.id == real_id, 'Confirmed track dropped prematurely during coasting.');
    assert(conf.is_coasted && conf.consecutive_misses == miss_k, 'Coasting counters mismatch.');
    assert(abs(conf.x_m - x_true) < 0.25, ...
        sprintf('Coasted position error too large at miss %d: %.3f m', miss_k, abs(conf.x_m - x_true)));
end
cov_trace_coasted = trace(conf.P);

% Frame 7: re-acquisition preserves ID and shrinks covariance
x_true = x_true + vx_true * dt;
[conf, trk_state, ~] = track_targets_kalman(trk_state, make_meas(x_true, y_true, vx_true), dt, cfg);
assert(numel(conf) == 1 && conf.id == real_id, 'Track ID changed after re-acquisition.');
assert(~conf.is_coasted && conf.consecutive_misses == 0, 'Coasting flag did not clear.');
assert(trace(conf.P) < cov_trace_coasted, 'Covariance did not shrink upon re-acquisition.');

% Frames 8..12: 5 consecutive missed detections -> track deleted on frame 12
for miss_k = 1:5
    [conf, trk_state, info_del] = track_targets_kalman(trk_state, struct([]), dt, cfg);
end
assert(isempty(conf) && isempty(trk_state.tracks), 'Track should be deleted after 5 consecutive misses.');
assert(ismember(real_id, info_del.deleted_ids), 'Deleted ID not reported in track_info.');

%% Test 2: Multi-target range-crossing trajectories (no ID swap across Stages 2-5)
ego_cross = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);
tgt_fast_closing = create_vehicle(1, 72.0,  3.5, 19.0, rcs_dbsm=12.0); % vx_rel = -6 m/s
tgt_opening      = create_vehicle(2, 52.0, -3.5, 27.0, rcs_dbsm=12.0); % vx_rel = +2 m/s
env_cross = struct('t', 0.0, 'dt', dt, 'ego', ego_cross, ...
    'targets', [tgt_fast_closing, tgt_opening]);

trk_cross = [];
n_cross = 45; % 2.25 s; targets cross in x around t = 1.25 s
id_hist = zeros(n_cross, 2);
err_cross_pos = zeros(n_cross, 2);

for k = 1:n_cross
    [cube_c, ~] = simulate_fmcw_frame(env_cross, cfg, noise_power=0.01, rng_seed=1000 + k);
    [det_c, ~] = process_range_doppler(cube_c, cfg);
    [aoa_c, ~] = estimate_aoa_mimo(det_c, cfg, method='cbf');
    [conf_c, trk_cross, ~] = track_targets_kalman(trk_cross, aoa_c, dt, cfg);

    if k >= 3
        assert(numel(conf_c) == 2, sprintf('Expected 2 confirmed tracks at step %d, got %d.', k, numel(conf_c)));
        for tidx = 1:2
            gt_x = env_cross.targets(tidx).x - env_cross.ego.x;
            gt_y = env_cross.targets(tidx).y - env_cross.ego.y;
            dists = hypot([conf_c.x_m] - gt_x, [conf_c.y_m] - gt_y);
            [min_d, best_i] = min(dists);
            id_hist(k, tidx) = conf_c(best_i).id;
            err_cross_pos(k, tidx) = min_d;
        end
    end
    env_cross = step_environment(env_cross, dt);
end

assert(all(id_hist(3:end, 1) == id_hist(3, 1)) && all(id_hist(3:end, 2) == id_hist(3, 2)), ...
    'Track ID swap occurred during crossing trajectories.');
assert(id_hist(3, 1) ~= id_hist(3, 2), 'Two crossing targets merged onto one ID.');
assert(mean(err_cross_pos(3:end, :), 'all') < 0.25, ...
    'Crossing multi-target position tracking RMSE exceeded threshold.');

%% Test 3: Full 25 s scenario_cut_in (Stages 1-5) with missed detections & clutter
env_sc = scenario_cut_in(cfg);
n_steps = round(cfg.sim.T_end / dt);

t_vec = zeros(1, n_steps);
gt_x = nan(2, n_steps);
gt_y = nan(2, n_steps);
gt_vx = nan(2, n_steps);
gt_vy = nan(2, n_steps);

trk_x = nan(2, n_steps);
trk_y = nan(2, n_steps);
trk_vx = nan(2, n_steps);
trk_vy = nan(2, n_steps);
trk_ids = zeros(2, n_steps);
coasted_mask = false(2, n_steps);
num_conf_hist = zeros(1, n_steps);

% Inject 3-frame dropouts during cut-in (t=6.00..6.10s) and deceleration (t=15.00..15.10s)
dropout_steps = [121, 122, 123, 301, 302, 303];
clutter_steps = [60, 360];

trk_sc = [];
for k = 1:n_steps
    t_vec(k) = env_sc.t;
    for j = 1:2
        gt_x(j, k)  = env_sc.targets(j).x  - env_sc.ego.x;
        gt_y(j, k)  = env_sc.targets(j).y  - env_sc.ego.y;
        gt_vx(j, k) = env_sc.targets(j).vx - env_sc.ego.vx;
        gt_vy(j, k) = env_sc.targets(j).vy - env_sc.ego.vy;
    end

    if ismember(k, dropout_steps)
        aoa_sc = struct([]);
    else
        [cube_sc, ~] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=2000 + k);
        [det_sc, ~] = process_range_doppler(cube_sc, cfg);
        [aoa_sc, ~] = estimate_aoa_mimo(det_sc, cfg, method='cbf');

        if ismember(k, clutter_steps)
            clutter_det = aoa_sc(1);
            clutter_det.x_m = 45.0;
            clutter_det.y_m = -7.5;
            clutter_det.range_m = hypot(45.0, -7.5);
            clutter_det.theta_rad = atan2(-7.5, 45.0);
            clutter_det.theta_deg = rad2deg(clutter_det.theta_rad);
            clutter_det.vr_mps = -3.0;
            clutter_det.snr_db = 22.0;
            aoa_sc(end + 1) = clutter_det; %#ok<AGROW>
        end
    end

    [conf_sc, trk_sc, ~] = track_targets_kalman(trk_sc, aoa_sc, dt, cfg);
    num_conf_hist(k) = numel(conf_sc);

    if k >= 3 && k <= 397
        % Both targets are well inside the forward radar FOV (|theta| < 85 deg)
        assert(numel(conf_sc) == 2, ...
            sprintf('Expected 2 confirmed tracks at step %d (t=%.2fs), got %d.', k, env_sc.t, numel(conf_sc)));
        for j = 1:2
            dists = hypot([conf_sc.x_m] - gt_x(j, k), [conf_sc.y_m] - gt_y(j, k));
            [~, bi] = min(dists);
            trk_x(j, k) = conf_sc(bi).x_m;
            trk_y(j, k) = conf_sc(bi).y_m;
            trk_vx(j, k) = conf_sc(bi).vx_mps;
            trk_vy(j, k) = conf_sc(bi).vy_mps;
            trk_ids(j, k) = conf_sc(bi).id;
            coasted_mask(j, k) = conf_sc(bi).is_coasted;
        end
    elseif k >= 408
        % Target 2 has passed behind ego (x_rel < 0 since t=20.05s) and been deleted
        assert(numel(conf_sc) == 1, ...
            sprintf('Expected 1 confirmed track after Tgt 2 exit at step %d (t=%.2fs), got %d.', ...
            k, env_sc.t, numel(conf_sc)));
        trk_x(1, k) = conf_sc(1).x_m;
        trk_y(1, k) = conf_sc(1).y_m;
        trk_vx(1, k) = conf_sc(1).vx_mps;
        trk_vy(1, k) = conf_sc(1).vy_mps;
        trk_ids(1, k) = conf_sc(1).id;
        coasted_mask(1, k) = conf_sc(1).is_coasted;
    elseif k >= 398
        % Transition window as Target 2 crosses |theta| ~ 90 deg: Target 1 must remain tracked
        dists1 = hypot([conf_sc.x_m] - gt_x(1, k), [conf_sc.y_m] - gt_y(1, k));
        [min_d1, bi1] = min(dists1);
        assert(min_d1 < 1.0, 'Target 1 lost during Target 2 FOV exit.');
        trk_x(1, k) = conf_sc(bi1).x_m;
        trk_y(1, k) = conf_sc(bi1).y_m;
        trk_vx(1, k) = conf_sc(bi1).vx_mps;
        trk_vy(1, k) = conf_sc(bi1).vy_mps;
        trk_ids(1, k) = conf_sc(bi1).id;
        coasted_mask(1, k) = conf_sc(bi1).is_coasted;
    end

    env_sc = step_environment(env_sc, dt);
end

% Verify persistent IDs across entire FOV residency (zero ID swaps or drops)
assert(all(trk_ids(1, 3:end) == trk_ids(1, 3)), 'Target 1 (cut-in) track ID changed.');
assert(all(trk_ids(2, 3:397) == trk_ids(2, 3)), 'Target 2 (adjacent) track ID changed in FOV.');
assert(trk_ids(1, 3) ~= trk_ids(2, 3), 'Targets merged onto the same track ID.');

% Verify tracking accuracy after initial transient
eval1 = 10:n_steps;
eval2 = 10:397;
rmse_x  = [sqrt(mean((trk_x(1, eval1)  - gt_x(1, eval1)).^2));  sqrt(mean((trk_x(2, eval2)  - gt_x(2, eval2)).^2))];
rmse_y  = [sqrt(mean((trk_y(1, eval1)  - gt_y(1, eval1)).^2));  sqrt(mean((trk_y(2, eval2)  - gt_y(2, eval2)).^2))];
rmse_vx = [sqrt(mean((trk_vx(1, eval1) - gt_vx(1, eval1)).^2)); sqrt(mean((trk_vx(2, eval2) - gt_vx(2, eval2)).^2))];
rmse_vy = [sqrt(mean((trk_vy(1, eval1) - gt_vy(1, eval1)).^2)); sqrt(mean((trk_vy(2, eval2) - gt_vy(2, eval2)).^2))];

assert(all(rmse_x < 0.30),  sprintf('Longitudinal tracking RMSE too large: [%.3f, %.3f] m', rmse_x));
assert(all(rmse_y < 0.45),  sprintf('Lateral tracking RMSE too large: [%.3f, %.3f] m', rmse_y));
assert(all(rmse_vx < 0.50), sprintf('Longitudinal velocity RMSE too large: [%.3f, %.3f] m/s', rmse_vx));

fprintf('Stage 5 Multi-Target Kalman Tracking passed all checks.\n');
fprintf('  Test 1 (Life cycle): confirmed ID=%d, survived 3 misses, re-acquired, deleted at 5 misses\n', real_id);
fprintf('  Test 2 (Crossing targets): mean pos err = %.3f m (zero ID swaps)\n', ...
    mean(err_cross_pos(3:end, :), 'all'));
fprintf('  Test 3 (25s Cut-In w/ dropouts & clutter):\n');
fprintf('    Cut-in Tgt 1 (ID=%d): RMSE x=%.3f m, y=%.3f m, vx=%.3f m/s, vy=%.3f m/s\n', ...
    trk_ids(1, 3), rmse_x(1), rmse_y(1), rmse_vx(1), rmse_vy(1));
fprintf('    Right  Tgt 2 (ID=%d): RMSE x=%.3f m, y=%.3f m, vx=%.3f m/s, vy=%.3f m/s\n', ...
    trk_ids(2, 3), rmse_x(2), rmse_y(2), rmse_vx(2), rmse_vy(2));

%% Diagnostic Figure
figure('Name', 'Stage 5: Multi-Target Kalman Tracking (Cut-In Scenario)', ...
    'Color', 'w', 'Position', [100, 100, 1000, 700]);

ax1 = subplot(2, 1, 1);
plot(ax1, t_vec, gt_y(1, :), 'r-', 'LineWidth', 2.0, 'DisplayName', 'Tgt 1 Truth y_{rel}');
hold(ax1, 'on');
plot(ax1, t_vec, trk_y(1, :), 'b--', 'LineWidth', 1.6, 'DisplayName', 'Tgt 1 Tracked y_{rel}');
plot(ax1, t_vec, gt_y(2, :), 'k-', 'LineWidth', 1.8, 'DisplayName', 'Tgt 2 Truth y_{rel}');
plot(ax1, t_vec, trk_y(2, :), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Tgt 2 Tracked y_{rel}');
c_pts = coasted_mask(1, :);
plot(ax1, t_vec(c_pts), trk_y(1, c_pts), 'mo', 'MarkerSize', 7, 'LineWidth', 1.5, ...
    'DisplayName', 'Coasted Frames (Dropout)');
xlabel(ax1, 'Time t [s]');
ylabel(ax1, 'Lateral Position y_{rel} [m]');
title(ax1, 'Stage 5 Lateral Position Tracking with Injected Dropouts & Clutter');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(2, 1, 2);
plot(ax2, t_vec, gt_vx(1, :), 'r-', 'LineWidth', 2.0, 'DisplayName', 'Tgt 1 Truth v_{x,rel}');
hold(ax2, 'on');
plot(ax2, t_vec, trk_vx(1, :), 'b--', 'LineWidth', 1.6, 'DisplayName', 'Tgt 1 Tracked v_{x,rel}');
plot(ax2, t_vec, gt_vx(2, :), 'k-', 'LineWidth', 1.8, 'DisplayName', 'Tgt 2 Truth v_{x,rel}');
plot(ax2, t_vec, trk_vx(2, :), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Tgt 2 Tracked v_{x,rel}');
xlabel(ax2, 'Time t [s]');
ylabel(ax2, 'Relative Longitudinal Velocity v_{x,rel} [m/s]');
title(ax2, 'Stage 5 Relative Longitudinal Velocity Tracking');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
