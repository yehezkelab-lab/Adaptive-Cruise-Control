%TEST_STAGE4_AOA Verify MIMO virtual array mapping, CBF & MUSIC AoA, and lateral position output.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'src', 'dsp'), ...
    fullfile(project_root, 'src', 'aoa'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();

%% Test 1: MIMO virtual array mapping (default 2x4 ULA & custom permuted mapping)
[aoa_empty, info_empty] = estimate_aoa_mimo(struct([]), cfg);
assert(isempty(aoa_empty), 'Empty detections should return empty target struct array.');
va = info_empty.virtual_array;
assert(va.num_virtual_rx == cfg.radar.num_tx * cfg.radar.num_rx, ...
    'Virtual Rx channel count mismatch.');
assert(va.num_unique == 8, 'Expected 8 unique virtual ULA elements.');
assert(max(abs(va.virtual_pos_lambda.' - (0:0.5:3.5))) < 1e-12, ...
    'Default virtual ULA element spacing mismatch.');

% Permuted Tx positions should still sort and produce the exact same AoA
theta_map_true = -18.4;
d_perm_tx = [2.0, 0.0]; % Swapped Tx order relative to [0, 2.0] lambda
d_rx = [0.0, 0.5, 1.0, 1.5];
% Build synthetic snapshot matching swapped Tx order
virt_perm_lambda = [d_perm_tx(1) + d_rx, d_perm_tx(2) + d_rx].';
snap_perm = exp(-1j * 2.0 * pi * virt_perm_lambda * sind(theta_map_true));
det_perm = struct('rx_vector', snap_perm, 'range_m', 50.0, 'vr_mps', 0.0);
[tgt_perm, ~] = estimate_aoa_mimo(det_perm, cfg, method='cbf', ...
    tx_pos_lambda=d_perm_tx, rx_pos_lambda=d_rx);
assert(abs(tgt_perm.theta_deg - theta_map_true) < 0.1, ...
    sprintf('Permuted MIMO mapping failed: est=%.2f deg, true=%.2f deg', ...
    tgt_perm.theta_deg, theta_map_true));

%% Test 2: Single-target AoA sweep across angles (CBF & MUSIC)
test_angles_deg = [-45.0, -20.0, -7.5, 0.0, 12.3, 28.0, 45.0];
R_single = 55.0;
ego_zero = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);

err_cbf_deg = zeros(size(test_angles_deg));
err_mus_deg = zeros(size(test_angles_deg));

for i = 1:numel(test_angles_deg)
    th = test_angles_deg(i);
    x_true = R_single * cosd(th);
    y_true = R_single * sind(th);
    tgt = create_vehicle(1, x_true, y_true, 21.0, rcs_dbsm=10.0);
    env = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego_zero, 'targets', tgt);

    [cube, ~] = simulate_fmcw_frame(env, cfg, noise_power=0.01, rng_seed=500 + i);
    [dets, ~] = process_range_doppler(cube, cfg);
    assert(numel(dets) == 1, sprintf('Expected 1 RD detection at angle %.1f deg.', th));

    [out_cbf, ~] = estimate_aoa_mimo(dets, cfg, method='cbf');
    [out_mus, ~] = estimate_aoa_mimo(dets, cfg, method='music');

    err_cbf_deg(i) = out_cbf.theta_deg - th;
    err_mus_deg(i) = out_mus.theta_deg - th;

    assert(abs(err_cbf_deg(i)) < 0.5, ...
        sprintf('CBF AoA error too large at %.1f deg: est=%.3f deg', th, out_cbf.theta_deg));
    assert(abs(err_mus_deg(i)) < 0.5, ...
        sprintf('MUSIC AoA error too large at %.1f deg: est=%.3f deg', th, out_mus.theta_deg));

    assert(abs(out_cbf.x_m - x_true) < 0.35 && abs(out_cbf.y_m - y_true) < 0.45, ...
        sprintf('CBF lateral/longitudinal mismatch at %.1f deg.', th));
    assert(abs(out_mus.x_m - x_true) < 0.35 && abs(out_mus.y_m - y_true) < 0.45, ...
        sprintf('MUSIC lateral/longitudinal mismatch at %.1f deg.', th));
end

%% Test 3: Multi-target AoA across distinct RD bins & Stage 1 cut-in scenario
% 3a. Three targets at distinct ranges, velocities, and angles
gt3 = [ ...
    35.0, -25.0, 20.0; ...
    62.0,   3.2, 23.0; ...
    88.0,  30.0, 17.5  ...
];
tgts3 = repmat(create_vehicle(1, 0, 0, 0), 1, size(gt3, 1));
for k = 1:size(gt3, 1)
    Rk = gt3(k, 1);
    thk = gt3(k, 2);
    vk = gt3(k, 3);
    tgts3(k) = create_vehicle(k, Rk * cosd(thk), Rk * sind(thk), vk, rcs_dbsm=12.0);
end
env3 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego_zero, 'targets', tgts3);
[cube3, meta3] = simulate_fmcw_frame(env3, cfg, noise_power=0.01, rng_seed=611);
[det3, ~] = process_range_doppler(cube3, cfg);
assert(numel(det3) == 3, sprintf('Expected 3 RD detections, got %d.', numel(det3)));

[aoa3_cbf, ~] = estimate_aoa_mimo(det3, cfg, method='cbf');
[aoa3_mus, ~] = estimate_aoa_mimo(det3, cfg, method='music');

for k = 1:numel(meta3.targets)
    gt = meta3.targets(k);
    gt_x = gt.range * cos(gt.azimuth_rad);
    gt_y = gt.range * sin(gt.azimuth_rad);

    [~, ic] = min(hypot([aoa3_cbf.x_m] - gt_x, [aoa3_cbf.y_m] - gt_y));
    [~, im] = min(hypot([aoa3_mus.x_m] - gt_x, [aoa3_mus.y_m] - gt_y));

    assert(abs(aoa3_cbf(ic).theta_deg - gt.azimuth_deg) < 0.5, ...
        sprintf('Multi-bin CBF AoA error too large for target %d.', k));
    assert(abs(aoa3_mus(im).theta_deg - gt.azimuth_deg) < 0.5, ...
        sprintf('Multi-bin MUSIC AoA error too large for target %d.', k));
    assert(abs(aoa3_cbf(ic).y_m - gt_y) < 0.45 && abs(aoa3_mus(im).y_m - gt_y) < 0.45, ...
        sprintf('Multi-bin lateral position error too large for target %d.', k));
end

% 3b. Cut-in scenario at t = 4.0 s (pre-cut-in) and t = 12.0 s (post-cut-in)
env_sc = scenario_cut_in(cfg);
for step_i = 1:round(4.0 / cfg.sim.dt)
    env_sc = step_environment(env_sc, cfg.sim.dt);
end
[cube_t4, meta_t4] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=704);
[det_t4, ~] = process_range_doppler(cube_t4, cfg);
[aoa_t4, ~] = estimate_aoa_mimo(det_t4, cfg, method='cbf');
assert(numel(aoa_t4) == numel(meta_t4.targets), 'Cut-in t=4s detection count mismatch.');
for k = 1:numel(meta_t4.targets)
    gt = meta_t4.targets(k);
    gt_x = gt.range * cos(gt.azimuth_rad);
    gt_y = gt.range * sin(gt.azimuth_rad);
    [dist_xy, idx_m] = min(hypot([aoa_t4.x_m] - gt_x, [aoa_t4.y_m] - gt_y));
    assert(dist_xy < 0.5, ...
        sprintf('Cut-in t=4s target %d position error=%.3f m.', gt.id, dist_xy));
    assert(abs(aoa_t4(idx_m).theta_deg - gt.azimuth_deg) < 0.5, ...
        sprintf('Cut-in t=4s target %d angle error too large.', gt.id));
end

for step_i = 1:round(8.0 / cfg.sim.dt)
    env_sc = step_environment(env_sc, cfg.sim.dt);
end
[cube_t12, meta_t12] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=712);
[det_t12, ~] = process_range_doppler(cube_t12, cfg);
[aoa_t12, ~] = estimate_aoa_mimo(det_t12, cfg, method='cbf');
assert(numel(aoa_t12) == numel(meta_t12.targets), 'Cut-in t=12s detection count mismatch.');
for k = 1:numel(meta_t12.targets)
    gt = meta_t12.targets(k);
    gt_x = gt.range * cos(gt.azimuth_rad);
    gt_y = gt.range * sin(gt.azimuth_rad);
    [dist_xy, idx_m] = min(hypot([aoa_t12.x_m] - gt_x, [aoa_t12.y_m] - gt_y));
    assert(dist_xy < 0.5, ...
        sprintf('Cut-in t=12s target %d position error=%.3f m.', gt.id, dist_xy));
    assert(abs(aoa_t12(idx_m).theta_deg - gt.azimuth_deg) < 0.5, ...
        sprintf('Cut-in t=12s target %d angle error too large.', gt.id));
end

%% Test 4: Same-RD-bin multi-target resolution (CBF wide vs MUSIC close)
% 4a. Wide angular separation (-22 deg, +22 deg) at identical range & velocity
R_same = 50.0;
v_same = 20.0;
ang_wide = [-22.0, 22.0];
t_wide = [ ...
    create_vehicle(1, R_same * cosd(ang_wide(1)), R_same * sind(ang_wide(1)), v_same, rcs_dbsm=10.0), ...
    create_vehicle(2, R_same * cosd(ang_wide(2)), R_same * sind(ang_wide(2)), v_same, rcs_dbsm=10.0) ...
];
env_wide = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego_zero, 'targets', t_wide);
[cube_wide, ~] = simulate_fmcw_frame(env_wide, cfg, noise_power=0.01, rng_seed=801);
[det_wide, ~] = process_range_doppler(cube_wide, cfg);
assert(numel(det_wide) == 1, 'Expected both wide-angle same-R/v targets in 1 RD bin.');

[aoa_wide_cbf, info_wide_cbf] = estimate_aoa_mimo(det_wide, cfg, method='cbf', max_sources_per_bin=2);
[aoa_wide_mus, info_wide_mus] = estimate_aoa_mimo(det_wide, cfg, method='music', max_sources_per_bin=2, num_sources=2);
assert(numel(aoa_wide_cbf) == 2, sprintf('CBF failed to resolve wide same-bin targets (got %d).', numel(aoa_wide_cbf)));
assert(numel(aoa_wide_mus) == 2, sprintf('MUSIC failed to resolve wide same-bin targets (got %d).', numel(aoa_wide_mus)));
assert(max(abs(sort([aoa_wide_cbf.theta_deg]) - ang_wide)) < 1.2, 'Wide-angle CBF error too large.');
assert(max(abs(sort([aoa_wide_mus.theta_deg]) - ang_wide)) < 0.8, 'Wide-angle MUSIC error too large.');

% 4b. Closely spaced targets (-7 deg, +7 deg) at identical range & velocity
ang_close = [-7.0, 7.0];
t_close = [ ...
    create_vehicle(1, R_same * cosd(ang_close(1)), R_same * sind(ang_close(1)), v_same, rcs_dbsm=10.0), ...
    create_vehicle(2, R_same * cosd(ang_close(2)), R_same * sind(ang_close(2)), v_same, rcs_dbsm=10.0) ...
];
env_close = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego_zero, 'targets', t_close);
[cube_close, ~] = simulate_fmcw_frame(env_close, cfg, noise_power=0.01, rng_seed=802);
[det_close, ~] = process_range_doppler(cube_close, cfg);
assert(numel(det_close) == 1, 'Expected both close-angle same-R/v targets in 1 RD bin.');

[aoa_close_cbf, info_close_cbf] = estimate_aoa_mimo(det_close, cfg, method='cbf', max_sources_per_bin=2);
[aoa_close_mus, info_close_mus] = estimate_aoa_mimo(det_close, cfg, method='music', max_sources_per_bin=2, num_sources=2);
[aoa_close_auto, ~] = estimate_aoa_mimo(det_close, cfg, method='music', max_sources_per_bin=2);

assert(numel(aoa_close_mus) == 2, sprintf('MUSIC (K=2) failed to resolve +/-7 deg targets (got %d).', numel(aoa_close_mus)));
assert(numel(aoa_close_auto) == 2, sprintf('MUSIC (auto-K) failed to resolve +/-7 deg targets (got %d).', numel(aoa_close_auto)));
assert(max(abs(sort([aoa_close_mus.theta_deg]) - ang_close)) < 0.5, ...
    'Close-angle MUSIC error too large.');
assert(max(abs(sort([aoa_close_auto.theta_deg]) - ang_close)) < 0.5, ...
    'Close-angle MUSIC (auto-K) error too large.');
assert(numel(aoa_close_cbf) < 2 || max(abs(sort([aoa_close_cbf.theta_deg]) - ang_close)) > 1.5, ...
    'Expected CBF to fail or show strong bias on closely spaced +/-7 deg targets.');

fprintf('Stage 4 MIMO AoA Estimation passed all checks.\n');
fprintf('  Test 2 Single-target max |err|: CBF = %.3f deg, MUSIC = %.3f deg\n', ...
    max(abs(err_cbf_deg)), max(abs(err_mus_deg)));
fprintf('  Test 3 Cut-in t=4s (x, y):  ');
for k = 1:numel(aoa_t4)
    fprintf('[%.2f m, %.2f m, %.2f deg] ', aoa_t4(k).x_m, aoa_t4(k).y_m, aoa_t4(k).theta_deg);
end
fprintf('\n');
fprintf('  Test 3 Cut-in t=12s (x, y): ');
for k = 1:numel(aoa_t12)
    fprintf('[%.2f m, %.2f m, %.2f deg] ', aoa_t12(k).x_m, aoa_t12(k).y_m, aoa_t12(k).theta_deg);
end
fprintf('\n');
fprintf('  Test 4 Same-bin (+/-22 deg): CBF = [%.2f, %.2f] deg | MUSIC = [%.2f, %.2f] deg\n', ...
    sort([aoa_wide_cbf.theta_deg]), sort([aoa_wide_mus.theta_deg]));
fprintf('  Test 4 Same-bin (+/-7 deg):  CBF found %d peak(s) | MUSIC (auto) = [%.2f, %.2f] deg\n', ...
    numel(aoa_close_cbf), sort([aoa_close_auto.theta_deg]));

%% Diagnostic Figure
figure('Name', 'Stage 4: MIMO AoA Spatial Spectra & Bird''s-Eye Positions', ...
    'Color', 'w', 'Position', [100, 100, 980, 680]);

ax1 = subplot(2, 1, 1);
plot(ax1, info_close_cbf.angle_grid_deg, info_close_cbf.spectra_db(1, :), 'b--', ...
    'LineWidth', 1.6, 'DisplayName', 'CBF (8-elem ULA)');
hold(ax1, 'on');
plot(ax1, info_close_mus.angle_grid_deg, info_close_mus.spectra_db(1, :), 'r-', ...
    'LineWidth', 1.8, 'DisplayName', 'FBSS-MUSIC');
xline(ax1, ang_close(1), 'k:', 'LineWidth', 1.4, 'DisplayName', 'Ground Truth (-7°, +7°)');
xline(ax1, ang_close(2), 'k:', 'LineWidth', 1.4, 'HandleVisibility', 'off');
xlim(ax1, [-60, 60]);
ylim(ax1, [-35, 2]);
xlabel(ax1, 'Azimuth Angle \theta [deg]');
ylabel(ax1, 'Normalized Spectrum [dB]');
title(ax1, 'Same-Bin Two-Target Super-Resolution (R = 50 m, \theta = \pm7°)');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(2, 1, 2);
gt4_xy = [[meta_t4.targets.range] .* cos([meta_t4.targets.azimuth_rad]); ...
          [meta_t4.targets.range] .* sin([meta_t4.targets.azimuth_rad])];
gt12_xy = [[meta_t12.targets.range] .* cos([meta_t12.targets.azimuth_rad]); ...
           [meta_t12.targets.range] .* sin([meta_t12.targets.azimuth_rad])];

plot(ax2, gt4_xy(1, :), gt4_xy(2, :), 'ro', 'MarkerSize', 10, 'LineWidth', 2.0, ...
    'DisplayName', 'Truth (t=4 s)');
hold(ax2, 'on');
plot(ax2, [aoa_t4.x_m], [aoa_t4.y_m], 'g+', 'MarkerSize', 11, 'LineWidth', 2.0, ...
    'DisplayName', 'AoA Est (t=4 s)');
plot(ax2, gt12_xy(1, :), gt12_xy(2, :), 'bs', 'MarkerSize', 10, 'LineWidth', 2.0, ...
    'DisplayName', 'Truth (t=12 s)');
plot(ax2, [aoa_t12.x_m], [aoa_t12.y_m], 'mx', 'MarkerSize', 11, 'LineWidth', 2.0, ...
    'DisplayName', 'AoA Est (t=12 s)');
yline(ax2, 3.5, 'k--', 'Alpha', 0.4, 'HandleVisibility', 'off');
yline(ax2, 0.0, 'k:', 'Alpha', 0.4, 'HandleVisibility', 'off');
yline(ax2, -3.5, 'k--', 'Alpha', 0.4, 'HandleVisibility', 'off');
xlim(ax2, [0, 100]);
ylim(ax2, [-6, 6]);
xlabel(ax2, 'Longitudinal Range x_{rel} [m]');
ylabel(ax2, 'Lateral Position y_{rel} [m]');
title(ax2, 'Cut-In Scenario Ego-Frame Lateral & Longitudinal Localization');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
