%TEST_STAGE7_ACC Verify cruise speed control, headway following, cut-in braking, and full closed-loop ACC.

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
    fullfile(project_root, 'src', 'control'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
dt = cfg.sim.dt;

%% Test 1: Cruise speed control (no lead target)
ego1 = create_vehicle(0, 0.0, 0.0, 18.0, is_ego=true);
env1 = struct('t', 0.0, 'dt', dt, 'ego', ego1, 'targets', []);
acc_st1 = [];
n1 = round(12.0 / dt);
v_hist1 = zeros(1, n1);
ax_hist1 = zeros(1, n1);

for k = 1:n1
    [ax1, acc_st1, info1] = compute_acc_control(env1.ego, [], acc_st1, cfg);
    assert(strcmp(info1.mode, 'cruise'), 'Expected cruise mode with no lead.');
    assert(ax1 >= cfg.acc.a_min - 1e-9 && ax1 <= cfg.acc.a_max + 1e-9, ...
        'Cruise ax_cmd exceeded limits.');
    v_hist1(k) = env1.ego.vx;
    ax_hist1(k) = ax1;
    env1 = step_environment(env1, dt, ax1);
end
assert(abs(env1.ego.vx - cfg.ego.v_set) < 0.05, ...
    sprintf('Cruise failed to converge to v_set: vx=%.3f m/s', env1.ego.vx));
assert(max(v_hist1) <= cfg.ego.v_set + 0.05, 'Cruise overshot v_set.');
assert(max(diff(ax_hist1) / dt) <= 3.0 + 1e-6, 'Cruise positive jerk exceeded limit.');

%% Test 2: Lead following, headway regulation, and smooth cruise<->follow transitions
ego2 = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);
tgt2 = create_vehicle(1, 65.0, 0.0, 20.0);
env2 = struct('t', 0.0, 'dt', dt, 'ego', ego2, 'targets', tgt2);
acc_st2 = [];
n2_follow = round(18.0 / dt);
n2_release = round(8.0 / dt);
ax_hist2 = zeros(1, n2_follow + n2_release);
modes2 = cell(1, n2_follow + n2_release);

for k = 1:(n2_follow + n2_release)
    if k <= n2_follow
        lead2 = struct('id', 1, ...
            'x_m', env2.targets(1).x - env2.ego.x, ...
            'vx_mps', env2.targets(1).vx - env2.ego.vx);
    else
        lead2 = []; % Lead exits lane -> smooth return to cruise
    end
    [ax2, acc_st2, info2] = compute_acc_control(env2.ego, lead2, acc_st2, cfg);
    assert(ax2 >= cfg.acc.a_min - 1e-9 && ax2 <= cfg.acc.a_max + 1e-9, ...
        'Follow ax_cmd exceeded limits.');
    ax_hist2(k) = ax2;
    modes2{k} = info2.mode;
    env2 = step_environment(env2, dt, ax2);

    if k == n2_follow
        gap_settled = env2.targets(1).x - env2.ego.x;
        d_des_settled = cfg.acc.d0 + cfg.acc.time_headway * env2.ego.vx;
        assert(strcmp(info2.mode, 'follow'), 'Expected follow mode at settled following.');
        assert(abs(env2.ego.vx - 20.0) < 0.15, ...
            sprintf('Ego failed to match lead speed: %.3f m/s', env2.ego.vx));
        assert(abs(gap_settled - d_des_settled) < 0.40, ...
            sprintf('Headway error too large: gap=%.2f m, des=%.2f m', gap_settled, d_des_settled));
    end
end
assert(strcmp(modes2{end}, 'cruise') && env2.ego.vx > 24.5, ...
    'Expected smooth return to cruise after lead exit.');
assert(max(abs(diff(ax_hist2)) / dt) <= 5.0 + 1e-6, ...
    'Normal follow/cruise transition jerk exceeded limit.');

%% Test 3: Close cut-in emergency braking
ego3 = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);
tgt3 = create_vehicle(1, 24.0, 0.0, 14.0); % Immediate close slow cut-in (vx_rel = -11 m/s)
env3 = struct('t', 0.0, 'dt', dt, 'ego', ego3, 'targets', tgt3);
acc_st3 = [];
n3 = round(10.0 / dt);
min_gap3 = inf;
min_ax3 = inf;

for k = 1:n3
    gap3 = env3.targets(1).x - env3.ego.x;
    min_gap3 = min(min_gap3, gap3);
    lead3 = struct('id', 1, 'x_m', gap3, 'vx_mps', env3.targets(1).vx - env3.ego.vx);
    [ax3, acc_st3, ~] = compute_acc_control(env3.ego, lead3, acc_st3, cfg);
    min_ax3 = min(min_ax3, ax3);
    assert(ax3 >= cfg.acc.a_min - 1e-9 && ax3 <= cfg.acc.a_max + 1e-9, ...
        'Emergency braking ax_cmd out of bounds.');
    env3 = step_environment(env3, dt, ax3);
end
assert(min_gap3 > 6.0, sprintf('Close cut-in collision/near-miss: min_gap=%.2f m', min_gap3));
assert(min_ax3 <= -3.5, 'Expected strong emergency deceleration on close cut-in.');

%% Test 4: Full Stages 1-7 closed-loop simulation on scenario_cut_in (25 s, 500 frames)
env_sc = scenario_cut_in(cfg);
n_steps = round(cfg.sim.T_end / dt);

t_vec = zeros(1, n_steps);
ego_vx_hist = zeros(1, n_steps);
ego_ax_hist = zeros(1, n_steps);
tgt1_vx_hist = zeros(1, n_steps);
true_gap_hist = zeros(1, n_steps);
d_des_hist = nan(1, n_steps);
mode_follow_hist = false(1, n_steps);

trk_state = [];
sel_state = [];
acc_state = [];

for k = 1:n_steps
    t_vec(k) = env_sc.t;
    ego_vx_hist(k) = env_sc.ego.vx;
    tgt1_vx_hist(k) = env_sc.targets(1).vx;
    true_gap_hist(k) = env_sc.targets(1).x - env_sc.ego.x;

    [cube, ~] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=4000 + k);
    [dets, ~] = process_range_doppler(cube, cfg);
    [aoas, ~] = estimate_aoa_mimo(dets, cfg, method='cbf');
    [conf_trks, trk_state, ~] = track_targets_kalman(trk_state, aoas, dt, cfg, ego_ax=env_sc.ego.ax);
    [lead, sel_state, ~] = select_lead_vehicle(conf_trks, sel_state, cfg);
    [ax_cmd, acc_state, acc_info] = compute_acc_control(env_sc.ego, lead, acc_state, cfg);

    assert(ax_cmd >= cfg.acc.a_min - 1e-9 && ax_cmd <= cfg.acc.a_max + 1e-9, ...
        sprintf('Closed-loop ax_cmd out of bounds at t=%.2fs.', env_sc.t));

    ego_ax_hist(k) = ax_cmd;
    d_des_hist(k) = acc_info.d_desired;
    mode_follow_hist(k) = strcmp(acc_info.mode, 'follow');

    env_sc = step_environment(env_sc, dt, ax_cmd);
end

% Before cut-in (t <= 5.0 s), ego must cruise steadily at v_set = 25 m/s
pre_idx = t_vec <= 5.0;
assert(max(abs(ego_vx_hist(pre_idx) - cfg.ego.v_set)) < 0.05, ...
    'Ego deviated from cruise v_set before cut-in.');

% Closed-loop safety: safe gap maintained throughout cut-in & braking
min_true_gap = min(true_gap_hist);
assert(min_true_gap > 15.0, sprintf('Unsafe minimum gap in cut-in scenario: %.2f m', min_true_gap));

% Ego must decelerate below 21 m/s when lead brakes to 18 m/s, then recover > 22 m/s
assert(min(ego_vx_hist) < 21.0, 'Ego did not slow sufficiently for braking cut-in vehicle.');
assert(ego_vx_hist(end) > 22.0, 'Ego did not recover speed after cut-in vehicle accelerated.');
assert(any(mode_follow_hist), 'ACC never entered follow mode during cut-in braking.');

fprintf('Stage 7 ACC Longitudinal Control passed all checks.\n');
fprintf('  Test 1 (Cruise 18->25 m/s): final v=%.2f m/s, max overshoot=%.3f m/s\n', ...
    env1.ego.vx, max(0, max(v_hist1) - cfg.ego.v_set));
fprintf('  Test 2 (Headway follow 20 m/s): gap=%.2f m (des=%.2f m), final cruise v=%.2f m/s\n', ...
    gap_settled, d_des_settled, env2.ego.vx);
fprintf('  Test 3 (Close cut-in 24 m, -11 m/s): min gap=%.2f m, peak decel=%.2f m/s^2\n', ...
    min_gap3, min_ax3);
fprintf('  Test 4 (25s Closed-loop cut-in): min gap=%.2f m, min v_ego=%.2f m/s, final v_ego=%.2f m/s, ax=[%.2f, %.2f] m/s^2\n', ...
    min_true_gap, min(ego_vx_hist), ego_vx_hist(end), min(ego_ax_hist), max(ego_ax_hist));

%% Diagnostic Figure
figure('Name', 'Stage 7: Closed-Loop Radar ACC Cut-In Response', ...
    'Color', 'w', 'Position', [100, 100, 1000, 760]);

ax1 = subplot(3, 1, 1);
plot(ax1, t_vec, ego_vx_hist, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Ego Speed v_{ego}');
hold(ax1, 'on');
plot(ax1, t_vec, tgt1_vx_hist, 'r--', 'LineWidth', 1.6, 'DisplayName', 'Cut-In Lead Speed v_{lead}');
yline(ax1, cfg.ego.v_set, 'k:', 'LineWidth', 1.2, 'DisplayName', 'Cruise Set Speed v_{set}');
ylabel(ax1, 'Speed [m/s]');
title(ax1, 'Stage 7 Closed-Loop Radar ACC: Speed, Gap & Acceleration (Cut-In Scenario)');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(3, 1, 2);
plot(ax2, t_vec, true_gap_hist, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Actual Gap x_{rel}');
hold(ax2, 'on');
plot(ax2, t_vec, d_des_hist, 'g--', 'LineWidth', 1.6, 'DisplayName', 'Desired Headway d_0 + \tau_h v_{ego}');
ylabel(ax2, 'Longitudinal Gap [m]');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

ax3 = subplot(3, 1, 3);
plot(ax3, t_vec, ego_ax_hist, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Commanded a_x');
hold(ax3, 'on');
plot(ax3, t_vec(mode_follow_hist), ego_ax_hist(mode_follow_hist), 'r.', ...
    'MarkerSize', 8, 'DisplayName', 'Follow Mode Active');
yline(ax3, cfg.acc.a_max, 'k--', 'Alpha', 0.5, 'HandleVisibility', 'off');
yline(ax3, cfg.acc.a_min, 'k--', 'Alpha', 0.5, 'HandleVisibility', 'off');
xlabel(ax3, 'Time t [s]');
ylabel(ax3, 'Acceleration [m/s^2]');
legend(ax3, 'Location', 'best');
grid(ax3, 'on');
hold(ax3, 'off');

drawnow;
