%TEST_STAGE1_ENV Run Stage 1 cut-in scenario, verify kinematics, and plot x vs y and vx vs t.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
env = scenario_cut_in(cfg);

dt = cfg.sim.dt;
num_steps = round(cfg.sim.T_end / dt);
num_samples = num_steps + 1;
num_targets = numel(env.targets);

% Preallocate logs
t_log = zeros(1, num_samples);
ego_x = zeros(1, num_samples);
ego_y = zeros(1, num_samples);
ego_vx = zeros(1, num_samples);

tgt_x = zeros(num_targets, num_samples);
tgt_y = zeros(num_targets, num_samples);
tgt_vx = zeros(num_targets, num_samples);
tgt_vy = zeros(num_targets, num_samples);

% Record initial state (t = 0)
t_log(1) = env.t;
ego_x(1) = env.ego.x;
ego_y(1) = env.ego.y;
ego_vx(1) = env.ego.vx;
for i = 1:num_targets
    tgt_x(i, 1) = env.targets(i).x;
    tgt_y(i, 1) = env.targets(i).y;
    tgt_vx(i, 1) = env.targets(i).vx;
    tgt_vy(i, 1) = env.targets(i).vy;
end

% Simulate environment
for k = 1:num_steps
    env = step_environment(env, dt);
    idx = k + 1;
    t_log(idx) = env.t;
    ego_x(idx) = env.ego.x;
    ego_y(idx) = env.ego.y;
    ego_vx(idx) = env.ego.vx;
    for i = 1:num_targets
        tgt_x(i, idx) = env.targets(i).x;
        tgt_y(i, idx) = env.targets(i).y;
        tgt_vx(i, idx) = env.targets(i).vx;
        tgt_vy(i, idx) = env.targets(i).vy;
    end
end

% --- Verification Checks ---
assert(abs(t_log(end) - cfg.sim.T_end) < 1e-9, 'Simulation end time mismatch.');
assert(all(isfinite([t_log, ego_x, ego_y, ego_vx])), 'Non-finite ego states detected.');
assert(all(isfinite([tgt_x(:); tgt_y(:); tgt_vx(:); tgt_vy(:)])), 'Non-finite target states detected.');

% Ego checks (constant cruise in center lane)
assert(all(abs(ego_y) < 1e-12), 'Ego deviated from center lane.');
assert(all(abs(ego_vx - cfg.ego.v_set) < 1e-12), 'Ego speed deviated from v_set.');
assert(abs(ego_x(end) - cfg.ego.v_set * cfg.sim.T_end) < 1e-9, 'Ego final x position mismatch.');

% Target 1 (Cut-in vehicle) checks
assert(abs(tgt_y(1, 1) - cfg.road.lane_width) < 1e-12, 'Cut-in vehicle did not start in left lane.');
assert(abs(tgt_y(1, end)) < 1e-9, 'Cut-in vehicle did not finish in center lane.');
assert(abs(tgt_vy(1, end)) < 1e-9, 'Cut-in vehicle lateral velocity not zero after lane change.');
assert(abs(min(tgt_vx(1, :)) - 18.0) < 1e-9, 'Cut-in vehicle minimum speed mismatch.');
assert(abs(tgt_vx(1, end) - 24.0) < 1e-9, 'Cut-in vehicle final speed mismatch.');
assert(min(tgt_x(1, :) - ego_x) > 0.0, 'Cut-in vehicle collided with ego in open-loop check.');

% Target 2 (Right-lane vehicle) checks
assert(all(abs(tgt_y(2, :) + cfg.road.lane_width) < 1e-12), 'Right-lane vehicle deviated from lane.');
assert(all(abs(tgt_vx(2, :) - 22.0) < 1e-12), 'Right-lane vehicle speed changed unexpectedly.');

fprintf('Stage 1 Environment Simulation passed all checks (T_end = %.2f s, steps = %d).\n', ...
    t_log(end), num_steps);
fprintf('  Ego final x = %.2f m, min longitudinal gap to cut-in = %.2f m.\n', ...
    ego_x(end), min(tgt_x(1, :) - ego_x));

% --- Plots: x vs y and vx vs t ---
fig = figure('Name', 'Stage 1: Environment Simulation (Cut-In Scenario)', ...
    'Color', 'w', 'Position', [100, 100, 960, 680]);

% Subplot 1: x vs y (Road Trajectories)
ax1 = subplot(2, 1, 1);
hold(ax1, 'on');

x_limits = [0, max([ego_x(end), tgt_x(:, end)']) + 20];
half_road = cfg.road.num_lanes * cfg.road.lane_width / 2;

% Road boundaries and lane dividers
yline(ax1,  half_road, 'k-',  'LineWidth', 1.5, 'HandleVisibility', 'off');
yline(ax1, -half_road, 'k-',  'LineWidth', 1.5, 'HandleVisibility', 'off');
for lc = env.road.lane_centers
    yline(ax1, lc, ':', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.0, 'HandleVisibility', 'off');
end
for d = 1:(cfg.road.num_lanes - 1)
    y_div = -half_road + d * cfg.road.lane_width;
    yline(ax1, y_div, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

% Vehicle trajectories
plot(ax1, ego_x, ego_y, 'b-', 'LineWidth', 2.0, 'DisplayName', 'Ego (id=0)');
plot(ax1, tgt_x(1, :), tgt_y(1, :), 'r-', 'LineWidth', 2.0, 'DisplayName', 'Cut-in Target (id=1)');
plot(ax1, tgt_x(2, :), tgt_y(2, :), 'g-', 'LineWidth', 2.0, 'DisplayName', 'Right-lane Target (id=2)');

% Start and end markers
plot(ax1, ego_x(1), ego_y(1), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 6, 'HandleVisibility', 'off');
plot(ax1, tgt_x(1, 1), tgt_y(1, 1), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6, 'HandleVisibility', 'off');
plot(ax1, tgt_x(2, 1), tgt_y(2, 1), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 6, 'HandleVisibility', 'off');

plot(ax1, ego_x(end), ego_y(end), 'bs', 'MarkerFaceColor', 'b', 'MarkerSize', 7, 'HandleVisibility', 'off');
plot(ax1, tgt_x(1, end), tgt_y(1, end), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 7, 'HandleVisibility', 'off');
plot(ax1, tgt_x(2, end), tgt_y(2, end), 'gs', 'MarkerFaceColor', 'g', 'MarkerSize', 7, 'HandleVisibility', 'off');

xlim(ax1, x_limits);
ylim(ax1, [-half_road - 0.8, half_road + 0.8]);
yticks(ax1, env.road.lane_centers);
xlabel(ax1, 'Longitudinal Position x [m]');
ylabel(ax1, 'Lateral Position y [m]');
title(ax1, 'Vehicle Trajectories (x vs y)');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

% Subplot 2: vx vs t (Longitudinal Velocity Profiles)
ax2 = subplot(2, 1, 2);
hold(ax2, 'on');

plot(ax2, t_log, ego_vx, 'b-', 'LineWidth', 2.0, 'DisplayName', 'Ego (id=0)');
plot(ax2, t_log, tgt_vx(1, :), 'r-', 'LineWidth', 2.0, 'DisplayName', 'Cut-in Target (id=1)');
plot(ax2, t_log, tgt_vx(2, :), 'g-', 'LineWidth', 2.0, 'DisplayName', 'Right-lane Target (id=2)');

xlim(ax2, [0, cfg.sim.T_end]);
ylim(ax2, [15, 28]);
xlabel(ax2, 'Time t [s]');
ylabel(ax2, 'Longitudinal Velocity v_x [m/s]');
title(ax2, 'Longitudinal Velocity Profiles (v_x vs t)');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
