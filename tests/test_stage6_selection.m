%TEST_STAGE6_SELECTION Verify ego-lane filtering, adjacent-lane rejection, hysteresis, and cut-in handover.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'src', 'dsp'), ...
    fullfile(project_root, 'src', 'aoa'), ...
    fullfile(project_root, 'src', 'tracking'), ...
    fullfile(project_root, 'src', 'selection'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
dt = cfg.sim.dt;

make_trk = @(id, xm, vxm, ym, vym) struct( ...
    'id', id, 'status', 'confirmed', ...
    'x_m', xm, 'vx_mps', vxm, 'y_m', ym, 'vy_mps', vym, ...
    'range_m', hypot(xm, ym), 'theta_rad', atan2(ym, xm), ...
    'theta_deg', rad2deg(atan2(ym, xm)), 'vr_mps', vxm, ...
    'snr_db', 55.0, 'is_coasted', false ...
);

%% Test 1: Ego-lane filtering, CIPV selection, and adjacent-lane rejection
[lead_empty, sel_s, info_empty] = select_lead_vehicle(struct([]), [], cfg);
assert(isempty(lead_empty) && ~info_empty.has_lead, 'Empty tracks should yield no lead.');

trks1 = [ ...
    make_trk(1, 25.0, -2.0,  3.50,  0.00), ... % Left lane (closer, must reject)
    make_trk(2, 30.0, -1.0, -3.40,  0.05), ... % Right lane (closer, must reject)
    make_trk(3, 48.0, -3.0,  0.40,  0.00), ... % Ego lane CIPV (must select)
    make_trk(4, 85.0, -1.0, -0.20,  0.00), ... % Ego lane farther
    make_trk(5,  0.2,  0.0,  0.00,  0.00)  ... % Below min_range_m (must reject)
];
[lead1, ~, info1] = select_lead_vehicle(trks1, [], cfg);
assert(info1.has_lead && lead1.id == 3, 'Expected ego-lane CIPV ID=3.');
assert(isequal(info1.in_path_ids, [3, 4]), 'Expected in-path IDs [3, 4].');
assert(all(ismember([1, 2, 5], info1.rejected_ids)), 'Adjacent/near tracks not rejected.');

%% Test 2: Lateral boundary hysteresis & longitudinal tie hysteresis
% 2a. Lateral jitter inside [enter_hw=1.68, exit_hw=2.10] must not drop lead
sel_lat = [];
y_seq = [1.50, 1.72, 1.88, 2.02, 1.75, 1.55];
for k = 1:numel(y_seq)
    [ld, sel_lat, inf_lat] = select_lead_vehicle(make_trk(10, 50.0, -2.0, y_seq(k), 0.0), sel_lat, cfg);
    assert(inf_lat.has_lead && ld.id == 10, ...
        sprintf('Lateral hysteresis dropped lead at step %d (y=%.2f m).', k, y_seq(k)));
end
% Exceeding exit_hw (2.25 m > 2.10 m) releases lead
[ld_out, ~, inf_out] = select_lead_vehicle(make_trk(10, 50.0, -2.0, 2.25, 0.2), sel_lat, cfg);
assert(isempty(ld_out) && ~inf_out.has_lead, 'Lead should release beyond exit hysteresis width.');

% 2b. Longitudinal near-tie oscillation must not chatter; clear closer lead switches immediately
sel_lon = [];
[ld_lon, sel_lon, ~] = select_lead_vehicle([make_trk(20, 50.0, 0, 0, 0), make_trk(21, 51.0, 0, 0.2, 0)], sel_lon, cfg);
assert(ld_lon.id == 20, 'Initial closest target ID=20 expected.');

x21_osc = [49.7, 50.3, 49.6, 50.1]; % Never persists 3 consecutive frames and < 1.5 m advantage
for k = 1:numel(x21_osc)
    [ld_lon, sel_lon, ~] = select_lead_vehicle( ...
        [make_trk(20, 50.0, 0, 0, 0), make_trk(21, x21_osc(k), 0, 0.2, 0)], sel_lon, cfg);
    assert(ld_lon.id == 20, sprintf('Longitudinal chatter occurred at step %d.', k));
end
% Clear 2.5 m advantage (>= 1.5 m) triggers immediate handover
[ld_lon, ~, ~] = select_lead_vehicle([make_trk(20, 50.0, 0, 0, 0), make_trk(21, 47.5, 0, 0.2, 0)], sel_lon, cfg);
assert(ld_lon.id == 21, 'Expected immediate handover when new target is 2.5 m closer.');

%% Test 3: Synthetic cut-in handover ahead of existing farther lead
sel_hand = [];
t_far = make_trk(30, 80.0, -1.0, 0.0, 0.0);
y_cut_seq = [2.60, 2.40, 2.15, 1.90, 1.60, 1.20, 0.60, 0.05];
selected_ids = zeros(1, numel(y_cut_seq));
cutin_flags = false(1, numel(y_cut_seq));

for k = 1:numel(y_cut_seq)
    t_cut = make_trk(31, 55.0, -4.0, y_cut_seq(k), -1.6);
    [ld_h, sel_hand, ~] = select_lead_vehicle([t_far, t_cut], sel_hand, cfg);
    selected_ids(k) = ld_h.id;
    cutin_flags(k) = ld_h.is_cut_in;
end
% Should hand over early (at step 2: y=2.40 m, before crossing 1.68 m) and stay on ID 31
assert(selected_ids(1) == 30, 'Frame 1 should stay on ID=30 until cut-in persists 2 frames.');
assert(selected_ids(2) == 31 && cutin_flags(2), 'Expected predictive cut-in handover at y=2.40 m.');
assert(all(selected_ids(2:end) == 31), 'Cut-in handover flickered after acquiring ID=31.');

%% Test 4: Full Stages 1-6 closed-loop cut-in scenario (25 s, 500 frames)
env_sc = scenario_cut_in(cfg);
n_steps = round(cfg.sim.T_end / dt);

t_vec = zeros(1, n_steps);
gt_y = nan(2, n_steps);
gt_x = nan(2, n_steps);
lead_id_hist = zeros(1, n_steps);
lead_x_hist = nan(1, n_steps);
lead_y_hist = nan(1, n_steps);
cutin_flag_hist = false(1, n_steps);

trk_state = [];
sel_state = [];

for k = 1:n_steps
    t_vec(k) = env_sc.t;
    for j = 1:2
        gt_x(j, k) = env_sc.targets(j).x - env_sc.ego.x;
        gt_y(j, k) = env_sc.targets(j).y - env_sc.ego.y;
    end

    [cube, ~] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=3000 + k);
    [dets, ~] = process_range_doppler(cube, cfg);
    [aoas, ~] = estimate_aoa_mimo(dets, cfg, method='cbf');
    [conf_trks, trk_state, ~] = track_targets_kalman(trk_state, aoas, dt, cfg);
    [lead, sel_state, sel_info] = select_lead_vehicle(conf_trks, sel_state, cfg);

    if sel_info.has_lead
        lead_id_hist(k) = lead.id;
        lead_x_hist(k) = lead.x_m;
        lead_y_hist(k) = lead.y_m;
        cutin_flag_hist(k) = lead.is_cut_in;
    end

    env_sc = step_environment(env_sc, dt);
end

% Before cut-in starts moving inward (t <= 5.0 s), neither adjacent-lane target may be selected
pre_idx = t_vec <= 5.0;
assert(all(lead_id_hist(pre_idx) == 0), ...
    'Adjacent-lane target falsely selected before cut-in maneuver.');

% Predictive cut-in should acquire Target 1 before it reaches the geometric lane boundary (t=6.0 s)
first_acq_idx = find(lead_id_hist > 0, 1, 'first');
assert(~isempty(first_acq_idx), 'Cut-in target was never selected.');
t_acq = t_vec(first_acq_idx);
y_acq = gt_y(1, first_acq_idx);
assert(t_acq < 6.0, sprintf('Cut-in acquisition happened too late (t=%.2fs, expected <6.0s).', t_acq));

% Once acquired, lead ID must remain constant with zero drops or switches through t=25.0 s
acq_id = lead_id_hist(first_acq_idx);
assert(all(lead_id_hist(first_acq_idx:end) == acq_id), ...
    'Lead target ID dropped or switched after cut-in handover.');

fprintf('Stage 6 Target Selection passed all checks.\n');
fprintf('  Test 1 (Lane filtering): selected ID=%d, rejected adjacent IDs=[%s]\n', ...
    lead1.id, num2str(info1.rejected_ids));
fprintf('  Test 3 (Synthetic handover): switched 30->31 early at y=%.2f m\n', y_cut_seq(2));
fprintf('  Test 4 (25s Cut-In pipeline): rejected adjacent lanes for t<=%.2fs, acquired cut-in ID=%d at t=%.2fs (y=%.2f m), held continuously to t=25.0s\n', ...
    t_vec(find(pre_idx, 1, 'last')), acq_id, t_acq, y_acq);

%% Diagnostic Figure
figure('Name', 'Stage 6: Ego-Lane Target Selection & Cut-In Handover', ...
    'Color', 'w', 'Position', [100, 100, 980, 660]);

ax1 = subplot(2, 1, 1);
plot(ax1, t_vec, gt_y(1, :), 'r-', 'LineWidth', 1.8, 'DisplayName', 'Tgt 1 Truth y_{rel} (Cut-In)');
hold(ax1, 'on');
plot(ax1, t_vec, gt_y(2, :), 'k--', 'LineWidth', 1.4, 'DisplayName', 'Tgt 2 Truth y_{rel} (Adjacent)');
plot(ax1, t_vec, lead_y_hist, 'bo', 'MarkerSize', 3.5, 'DisplayName', 'Selected Lead y_{rel}');
yline(ax1,  0.48 * cfg.road.lane_width, 'g--', 'LineWidth', 1.2, 'DisplayName', 'Lane Enter Band (\pm1.68 m)');
yline(ax1, -0.48 * cfg.road.lane_width, 'g--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(ax1,  0.60 * cfg.road.lane_width, 'm:', 'LineWidth', 1.2, 'DisplayName', 'Hysteresis Exit (\pm2.10 m)');
yline(ax1, -0.60 * cfg.road.lane_width, 'm:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(ax1, t_acq, 'c-.', 'LineWidth', 1.5, 'DisplayName', sprintf('Cut-In Handover (t=%.2fs)', t_acq));
ylim(ax1, [-4.5, 4.5]);
xlabel(ax1, 'Time t [s]');
ylabel(ax1, 'Lateral Offset y_{rel} [m]');
title(ax1, 'Stage 6 Target Selection: Lane Filtering & Cut-In Handover');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(2, 1, 2);
stairs(ax2, t_vec, lead_id_hist, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Active Lead Track ID');
hold(ax2, 'on');
plot(ax2, t_vec(cutin_flag_hist), lead_id_hist(cutin_flag_hist), 'ro', ...
    'MarkerSize', 5, 'LineWidth', 1.5, 'DisplayName', 'Predictive Cut-In Active');
ylim(ax2, [-0.5, max(lead_id_hist) + 1]);
xlabel(ax2, 'Time t [s]');
ylabel(ax2, 'Selected Track ID (0 = No Lead)');
title(ax2, 'Active Lead Vehicle ID Timeline (Zero Adjacent False Triggers)');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
