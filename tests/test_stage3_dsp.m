%TEST_STAGE3_DSP Verify Range-Doppler processing, CA-CFAR detection, peak extraction, and SNR.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'src', 'dsp'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
r = cfg.radar;

%% Test 1: Off-bin single target range & velocity accuracy
ego1 = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);
R_off = 65.3;
vr_off = -6.2;
tgt1 = create_vehicle(1, R_off, 0.0, 25.0 + vr_off, rcs_dbsm=10.0);
env1 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt1);

[cube1, meta1] = simulate_fmcw_frame(env1, cfg, noise_power=0.01, rng_seed=101);
[det1, rd1] = process_range_doppler(cube1, cfg);

assert(numel(det1) == 1, sprintf('Expected 1 detection, got %d.', numel(det1)));
assert(abs(det1.range_m - R_off) < 0.05, ...
    sprintf('Range error too large: est=%.4f m, true=%.4f m', det1.range_m, R_off));
assert(abs(det1.vr_mps - vr_off) < 0.15, ...
    sprintf('Velocity error too large: est=%.4f m/s, true=%.4f m/s', det1.vr_mps, vr_off));
assert(numel(det1.rx_vector) == meta1.num_virtual_rx, ...
    'Detection rx_vector length mismatch.');

%% Test 2: Analytical SNR verification on an on-bin target
n_fft_r = 1024;
n_fft_d = 64;
fb_bin = 400 * (r.fs / n_fft_r);
fd_bin = -10 * ((1.0 / r.Tc) / n_fft_d);
vr_bin = fd_bin * r.lambda / 2.0;
R_bin = (fb_bin - fd_bin) * r.c / (2.0 * r.S);

tgt2 = create_vehicle(1, R_bin, 0.0, 25.0 + vr_bin, rcs_dbsm=10.0);
env2 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt2);
noise_var = 0.01;
[cube2, meta2] = simulate_fmcw_frame(env2, cfg, noise_power=noise_var, rng_seed=202);
[det2, ~] = process_range_doppler(cube2, cfg);

assert(numel(det2) == 1, 'Expected 1 detection for on-bin target.');

% Theoretical 2D Blackman-Harris coherent gain
n_s = meta2.num_samples;
n_c = meta2.num_chirps;
ph_r = 2.0 * pi * (0:(n_s - 1)).' / (n_s - 1);
ph_d = 2.0 * pi * (0:(n_c - 1)).' / (n_c - 1);
w_r = 0.35875 - 0.48829 * cos(ph_r) + 0.14128 * cos(2.0 * ph_r) - 0.01168 * cos(3.0 * ph_r);
w_d = 0.35875 - 0.48829 * cos(ph_d) + 0.14128 * cos(2.0 * ph_d) - 0.01168 * cos(3.0 * ph_d);
gw_r = (sum(w_r)^2) / sum(w_r.^2);
gw_d = (sum(w_d)^2) / sum(w_d.^2);
amp2 = meta2.targets(1).amplitude;
snr_ana_db = 10.0 * log10((amp2^2 / noise_var) * gw_r * gw_d);

assert(abs(det2.snr_db - snr_ana_db) < 1.5, ...
    sprintf('Estimated SNR mismatch: est=%.2f dB, ana=%.2f dB', det2.snr_db, snr_ana_db));

%% Test 3: SNR scaling with range (1/R^4) and noise variance
tgt_near = create_vehicle(1, 40.0, 0.0, 20.0, rcs_dbsm=10.0);
tgt_far  = create_vehicle(1, 80.0, 0.0, 20.0, rcs_dbsm=10.0);
[c_near, ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt_near), ...
    cfg, noise_power=0.01, rng_seed=301);
[c_far,  ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt_far), ...
    cfg, noise_power=0.01, rng_seed=302);
[c_hi_n, ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt_near), ...
    cfg, noise_power=0.10, rng_seed=303);

[d_near, ~] = process_range_doppler(c_near, cfg);
[d_far,  ~] = process_range_doppler(c_far,  cfg);
[d_hi_n, ~] = process_range_doppler(c_hi_n, cfg);

assert(abs((d_near(1).snr_db - d_far(1).snr_db) - 10*log10(2^4)) < 2.0, ...
    'Range 1/R^4 SNR scaling mismatch.');
assert(abs((d_near(1).snr_db - d_hi_n(1).snr_db) - 10.0) < 1.5, ...
    'Noise power SNR scaling mismatch.');

%% Test 4: Pure noise floor & false alarm control
env_empty = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', []);
[c_empty, m_empty] = simulate_fmcw_frame(env_empty, cfg, noise_power=0.01, rng_seed=404);
[det_empty, rd_empty] = process_range_doppler(c_empty, cfg);

expected_noise_floor = m_empty.num_virtual_rx * 0.01;
emp_noise_floor = median(rd_empty.noise_map(:));
assert(abs(emp_noise_floor - expected_noise_floor) / expected_noise_floor < 0.05, ...
    sprintf('CFAR noise floor mismatch: est=%.5f, expected=%.5f', emp_noise_floor, expected_noise_floor));
assert(numel(det_empty) <= 3, ...
    sprintf('Too many false alarms in pure noise: %d', numel(det_empty)));

%% Test 5: Multi-target Stage 1 cut-in scenario at t = 12.0 s
env_sc = scenario_cut_in(cfg);
for k = 1:round(12.0 / cfg.sim.dt)
    env_sc = step_environment(env_sc, cfg.sim.dt);
end
[cube_sc, meta_sc] = simulate_fmcw_frame(env_sc, cfg, noise_power=0.01, rng_seed=7);
[det_sc, rd_sc] = process_range_doppler(cube_sc, cfg);

assert(numel(det_sc) == numel(meta_sc.targets), ...
    sprintf('Expected %d detections in cut-in frame, got %d.', numel(meta_sc.targets), numel(det_sc)));

for i = 1:numel(meta_sc.targets)
    gt = meta_sc.targets(i);
    dists = hypot([det_sc.range_m] - gt.range, [det_sc.vr_mps] - gt.vr);
    [min_d, best_idx] = min(dists);
    assert(min_d < 0.5, sprintf('Missing target id=%d near R=%.2f m, vr=%.2f m/s.', gt.id, gt.range, gt.vr));
    m = det_sc(best_idx);
    assert(abs(m.range_m - gt.range) < 0.15, 'Cut-in target range error >= dR.');
    assert(abs(m.vr_mps - gt.vr) < 0.35, 'Cut-in target velocity error too large.');
    assert(m.snr_db > 20.0, 'Cut-in target SNR unexpectedly low.');
end

fprintf('Stage 3 DSP & CA-CFAR passed all checks.\n');
fprintf('  Test 1 (Off-bin 65.30 m, -6.20 m/s): R=%.3f m, vr=%.3f m/s, SNR=%.2f dB\n', ...
    det1.range_m, det1.vr_mps, det1.snr_db);
fprintf('  Test 2 (On-bin SNR check): est=%.2f dB, analytical=%.2f dB\n', ...
    det2.snr_db, snr_ana_db);
for i = 1:numel(det_sc)
    fprintf('  Test 5 Detection %d: R=%.2f m, vr=%.2f m/s, SNR=%.2f dB\n', ...
        i, det_sc(i).range_m, det_sc(i).vr_mps, det_sc(i).snr_db);
end

% Plot Range-Doppler map + CFAR detections & Range cut
figure('Name', 'Stage 3: Range-Doppler Map & CA-CFAR Detections', ...
    'Color', 'w', 'Position', [100, 100, 960, 680]);

ax1 = subplot(2, 1, 1);
rd_norm_db = rd_sc.rd_map_db - max(rd_sc.rd_map_db(:));
imagesc(ax1, rd_sc.velocity_axis, rd_sc.range_axis, rd_norm_db);
set(ax1, 'YDir', 'normal');
hold(ax1, 'on');
plot(ax1, [meta_sc.targets.vr], [meta_sc.targets.range], 'ro', ...
    'MarkerSize', 11, 'LineWidth', 2.0, 'DisplayName', 'Ground Truth');
plot(ax1, [det_sc.vr_mps], [det_sc.range_m], 'g+', ...
    'MarkerSize', 11, 'LineWidth', 2.0, 'DisplayName', 'CA-CFAR Detections');
ylim(ax1, [0, 150]);
clim(ax1, [-60, 0]);
colorbar(ax1);
xlabel(ax1, 'Radial Velocity v_r [m/s]');
ylabel(ax1, 'Range R [m]');
title(ax1, 'Range-Doppler Map with CA-CFAR Detections (t = 12.0 s)');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(2, 1, 2);
d_cut = det_sc(1).d_bin;
plot(ax2, rd_sc.range_axis, 10*log10(rd_sc.rd_map(:, d_cut) + eps), 'b-', ...
    'LineWidth', 1.5, 'DisplayName', 'RD Power Slice');
hold(ax2, 'on');
plot(ax2, rd_sc.range_axis, 10*log10(rd_sc.threshold_map(:, d_cut) + eps), 'r--', ...
    'LineWidth', 1.4, 'DisplayName', sprintf('CA-CFAR Threshold (P_{fa}=1e-7, \\alpha=%.2f)', rd_sc.alpha_cfar));
plot(ax2, rd_sc.range_axis, 10*log10(rd_sc.noise_map(:, d_cut) + eps), 'k:', ...
    'LineWidth', 1.2, 'DisplayName', 'Estimated Noise Floor');
xlim(ax2, [0, 150]);
xlabel(ax2, 'Range R [m]');
ylabel(ax2, 'Power [dB]');
title(ax2, sprintf('Range Cut at Peak Doppler Bin (v_r = %.2f m/s, SNR = %.1f dB)', ...
    det_sc(1).vr_mps, det_sc(1).snr_db));
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
