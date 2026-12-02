%TEST_STAGE2_RADAR Verify FMCW IF beat frequency, Doppler, scaling, AoA phase, and AWGN.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'env'), ...
    fullfile(project_root, 'src', 'radar'), ...
    fullfile(project_root, 'scenarios') ...
);

cfg = default_config();
r = cfg.radar;

%% Test 1: Stationary target - analytical range beat frequency
ego1 = create_vehicle(0, 0.0, 0.0, 0.0, is_ego=true);
tgt1 = create_vehicle(1, 60.0, 0.0, 0.0, rcs_dbsm=10.0);
env1 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt1);

[cube1, meta1] = simulate_fmcw_frame(env1, cfg, enable_noise=false);
assert(isequal(size(cube1), [1000, r.num_chirps, r.num_tx * r.num_rx]), ...
    'Unexpected IF cube dimensions.');

N_fft_r = 32768;
N_fft_d = 4096;
df_r = r.fs / N_fft_r;
df_d = (1.0 / r.Tc) / N_fft_d;

spec_r1 = abs(fft(cube1(:, 1, 1), N_fft_r));
[~, idx_r1] = max(spec_r1);
fb_est1 = (idx_r1 - 1) * df_r;
fb_ana1 = 2.0 * r.S * 60.0 / r.c;

assert(abs(fb_est1 - fb_ana1) <= df_r, ...
    sprintf('Stationary beat freq mismatch: est=%.2f Hz, ana=%.2f Hz', fb_est1, fb_ana1));

spec_d1 = abs(fftshift(fft(cube1(1, :, 1), N_fft_d)));
f_d_axis = (-N_fft_d/2 : N_fft_d/2 - 1) * df_d;
[~, idx_d1] = max(spec_d1);
fd_est1 = f_d_axis(idx_d1);
assert(abs(fd_est1) <= df_d, 'Stationary target Doppler should be 0 Hz.');

%% Test 2: Moving target - coupled range + Doppler beat frequency and slow-time Doppler
ego2 = create_vehicle(0, 0.0, 0.0, 25.0, is_ego=true);
tgt2 = create_vehicle(1, 85.0, 0.0, 18.0, rcs_dbsm=10.0); % vr = -7.0 m/s (closing)
env2 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego2, 'targets', tgt2);

[cube2, meta2] = simulate_fmcw_frame(env2, cfg, enable_noise=false);

R_ana2 = 85.0;
vr_ana2 = -7.0;
fd_ana2 = 2.0 * vr_ana2 / r.lambda;
fb_ana2 = (2.0 * r.S * R_ana2 / r.c) + fd_ana2;

% Fast-time beat frequency (includes range + Doppler coupling)
spec_r2 = abs(fft(cube2(:, 1, 1), N_fft_r));
[~, idx_r2] = max(spec_r2);
fb_est2 = (idx_r2 - 1) * df_r;
assert(abs(fb_est2 - fb_ana2) <= df_r, ...
    sprintf('Moving beat freq mismatch: est=%.2f Hz, ana=%.2f Hz', fb_est2, fb_ana2));

% Slow-time Doppler frequency at the range bin
spec_d2 = abs(fftshift(fft(cube2(1, :, 1), N_fft_d)));
[~, idx_d2] = max(spec_d2);
fd_est2 = f_d_axis(idx_d2);
assert(abs(fd_est2 - fd_ana2) <= df_d, ...
    sprintf('Doppler freq mismatch: est=%.2f Hz, ana=%.2f Hz', fd_est2, fd_ana2));

% Verify decoupled range & radial velocity estimate
R_est2 = (fb_est2 - fd_est2) * r.c / (2.0 * r.S);
vr_est2 = fd_est2 * r.lambda / 2.0;
assert(abs(R_est2 - R_ana2) < 0.02, 'Decoupled range estimate error too large.');
assert(abs(vr_est2 - vr_ana2) < 0.02, 'Radial velocity estimate error too large.');

%% Test 3: Off-axis target - spatial phase across virtual Rx channels
theta_deg = 15.0;
R3 = 40.0;
ego3 = create_vehicle(0, 0.0, 0.0, 0.0, is_ego=true);
tgt3 = create_vehicle(1, R3 * cosd(theta_deg), R3 * sind(theta_deg), 0.0);
env3 = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego3, 'targets', tgt3);

[cube3, ~] = simulate_fmcw_frame(env3, cfg, enable_noise=false);
dphi_meas = angle(cube3(1, 1, 2) / cube3(1, 1, 1));
dphi_ana = -pi * sind(theta_deg);
dphi_err = mod((dphi_meas - dphi_ana) + pi, 2*pi) - pi;
assert(abs(dphi_err) < 1e-3, ...
    'Virtual Rx channel spatial phase does not match ULA steering.');

%% Test 4: Range (1/R^2) & RCS (sqrt(sigma)) scaling and AWGN noise power
tgt4_near = create_vehicle(1, 40.0, 0.0, 0.0, rcs_dbsm=10.0);
tgt4_far  = create_vehicle(1, 80.0, 0.0, 0.0, rcs_dbsm=10.0);
tgt4_rcs  = create_vehicle(1, 80.0, 0.0, 0.0, rcs_dbsm=16.0);

[c_near, ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt4_near), ...
    cfg, enable_noise=false);
[c_far,  ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt4_far), ...
    cfg, enable_noise=false);
[c_rcs,  ~] = simulate_fmcw_frame(struct('t', 0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', tgt4_rcs), ...
    cfg, enable_noise=false);

ratio_range = abs(c_near(1, 1, 1)) / abs(c_far(1, 1, 1));
assert(abs(ratio_range - 4.0) < 1e-9, '1/R^2 amplitude scaling mismatch.');

ratio_rcs = abs(c_rcs(1, 1, 1)) / abs(c_far(1, 1, 1));
assert(abs(ratio_rcs - 10^((16.0 - 10.0) / 20.0)) < 1e-9, 'sqrt(RCS) amplitude scaling mismatch.');

% AWGN empirical variance check (empty scene -> pure noise)
noise_var_target = 0.025;
env_empty = struct('t', 0.0, 'dt', cfg.sim.dt, 'ego', ego1, 'targets', []);
[c_noise, ~] = simulate_fmcw_frame(env_empty, cfg, enable_noise=true, ...
    noise_power=noise_var_target, rng_seed=42);
emp_var = mean(abs(c_noise(:)).^2);
assert(abs(emp_var - noise_var_target) / noise_var_target < 0.02, ...
    sprintf('AWGN empirical variance mismatch: %.5f vs %.5f', emp_var, noise_var_target));

%% Test 5: Multi-target Stage 1 cut-in scenario integration & plots
env_sc = scenario_cut_in(cfg);
steps_to_12s = round(12.0 / cfg.sim.dt);
for k = 1:steps_to_12s
    env_sc = step_environment(env_sc, cfg.sim.dt);
end
[cube_sc, meta_sc] = simulate_fmcw_frame(env_sc, cfg, enable_noise=true, ...
    noise_power=0.01, rng_seed=7);

assert(numel(meta_sc.targets) == 2, 'Expected 2 targets in forward FOV at t=12s.');

% 2D Range-Doppler spectrum (summed non-coherently across virtual Rx channels)
N_r = 2048;
N_d = 256;
win_r = 0.5 * (1 - cos(2 * pi * (0:(meta_sc.num_samples - 1))' / (meta_sc.num_samples - 1)));
win_d = 0.5 * (1 - cos(2 * pi * (0:(meta_sc.num_chirps - 1)) / (meta_sc.num_chirps - 1)));
rd_power = zeros(N_r, N_d);
for ch = 1:meta_sc.num_virtual_rx
    x_win = cube_sc(:, :, ch) .* (win_r * win_d);
    RD = fftshift(fft2(x_win, N_r, N_d), 2);
    rd_power = rd_power + abs(RD).^2;
end
rd_db = 10 * log10(rd_power / max(rd_power(:)) + 1e-12);

f_b_axis = (0:(N_r - 1)) * (r.fs / N_r);
R_axis = f_b_axis * r.c / (2.0 * r.S);
f_d_axis_2d = (-N_d/2 : N_d/2 - 1) * ((1.0 / r.Tc) / N_d);
v_axis = f_d_axis_2d * r.lambda / 2.0;

% Verify each ground-truth target lies near a strong peak in the RD map
for i = 1:numel(meta_sc.targets)
    gt = meta_sc.targets(i);
    [~, ri] = min(abs(R_axis - gt.range));
    [~, vi] = min(abs(v_axis - gt.vr));
    local_patch = rd_db(max(1, ri-3):min(N_r, ri+3), max(1, vi-3):min(N_d, vi+3));
    assert(max(local_patch(:)) > -25.0, ...
        sprintf('Target id=%d missing from Range-Doppler spectrum.', gt.id));
end

fprintf('Stage 2 FMCW Radar Simulation passed all checks.\n');
fprintf('  Test 1 (Stationary 60 m): fb_est = %.3f MHz (ana = %.3f MHz)\n', ...
    fb_est1 / 1e6, fb_ana1 / 1e6);
fprintf('  Test 2 (Moving 85 m, -7 m/s): fb_est = %.4f MHz (ana = %.4f MHz), fd_est = %.1f Hz (ana = %.1f Hz)\n', ...
    fb_est2 / 1e6, fb_ana2 / 1e6, fd_est2, fd_ana2);
fprintf('  Test 5 (Cut-in t=12 s): Target 1 R=%.2f m, vr=%.2f m/s | Target 2 R=%.2f m, vr=%.2f m/s\n', ...
    meta_sc.targets(1).range, meta_sc.targets(1).vr, ...
    meta_sc.targets(2).range, meta_sc.targets(2).vr);

% Plot fast-time beat spectrum (Test 2) and 2D Range-Doppler map (Test 5)
figure('Name', 'Stage 2: FMCW Radar Beat Frequency & Range-Doppler Verification', ...
    'Color', 'w', 'Position', [100, 100, 960, 680]);

ax1 = subplot(2, 1, 1);
f_r_mhz = (0:(N_fft_r - 1)) * (df_r / 1e6);
spec_r2_db = 20 * log10(spec_r2 / max(spec_r2) + 1e-12);
plot(ax1, f_r_mhz, spec_r2_db, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Measured IF Spectrum');
hold(ax1, 'on');
xline(ax1, fb_ana2 / 1e6, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Analytical f_b = 2SR/c + f_d');
xlim(ax1, [max(0, fb_ana2/1e6 - 1.5), fb_ana2/1e6 + 1.5]);
ylim(ax1, [-60, 5]);
xlabel(ax1, 'Beat Frequency f_b [MHz]');
ylabel(ax1, 'Normalized Magnitude [dB]');
title(ax1, sprintf('Test 2: Beat Frequency Verification (R = %.1f m, v_r = %.1f m/s)', R_ana2, vr_ana2));
legend(ax1, 'Location', 'best');
grid(ax1, 'on');
hold(ax1, 'off');

ax2 = subplot(2, 1, 2);
imagesc(ax2, v_axis, R_axis, rd_db);
set(ax2, 'YDir', 'normal');
hold(ax2, 'on');
for i = 1:numel(meta_sc.targets)
    gt = meta_sc.targets(i);
    plot(ax2, gt.vr, gt.range, 'ro', 'MarkerSize', 10, 'LineWidth', 2.0, ...
        'DisplayName', sprintf('Truth id=%d (R=%.1fm, v_r=%.1fm/s)', gt.id, gt.range, gt.vr));
end
ylim(ax2, [0, r.fs * r.c / (2 * r.S)]);
clim(ax2, [-50, 0]);
colorbar(ax2);
xlabel(ax2, 'Radial Velocity v_r [m/s]');
ylabel(ax2, 'Range R [m]');
title(ax2, 'Test 5: 2D Range-Doppler Map at t = 12.0 s (Cut-In Scenario)');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');
hold(ax2, 'off');

drawnow;
