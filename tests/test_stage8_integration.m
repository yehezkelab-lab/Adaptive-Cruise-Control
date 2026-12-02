%TEST_STAGE8_INTEGRATION Verify end-to-end Stages 1-7 demo execution and metrics.

this_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(this_dir);
addpath( ...
    fullfile(project_root, 'config'), ...
    fullfile(project_root, 'src', 'viz') ...
);

cfg = default_config();

%% 1. Full 25 s closed-loop integration run with CBF AoA & summary figure
res_cbf = run_full_acc_demo(cfg, aoa_method='cbf', show_plot=true, verbose=true);
m = res_cbf.metrics;

assert(m.num_frames == round(cfg.sim.T_end / cfg.sim.dt), ...
    'Unexpected frame count in end-to-end demo.');
assert(all(isfinite(res_cbf.ego_vx)) && all(isfinite(res_cbf.ego_ax)), ...
    'Non-finite ego states encountered.');
assert(~isempty(res_cbf.fig) && isgraphics(res_cbf.fig), ...
    'Expected valid summary figure handle.');

% Cut-in acquisition, safety gap, tracking accuracy, and ACC response checks
assert(m.t_cutin_acq_s > 5.0 && m.t_cutin_acq_s < 6.0, ...
    sprintf('Unexpected cut-in acquisition time: %.2f s', m.t_cutin_acq_s));
assert(m.min_gap_m > 25.0, ...
    sprintf('Minimum gap too small: %.2f m', m.min_gap_m));
assert(m.rmse_x_m < 0.15 && m.rmse_y_m < 0.30 && m.rmse_vx_mps < 0.25, ...
    sprintf('Lead tracking RMSE too large: x=%.3f, y=%.3f, vx=%.3f', ...
    m.rmse_x_m, m.rmse_y_m, m.rmse_vx_mps));
assert(m.min_ax_mps2 >= cfg.acc.a_min - 1e-9 && m.max_ax_mps2 <= cfg.acc.a_max + 1e-9, ...
    'ACC acceleration bounds violated.');
assert(m.min_ego_speed_mps < 21.0 && m.final_ego_speed_mps > 22.0, ...
    'ACC failed to slow for braking cut-in and recover speed.');
assert(m.follow_fraction > 0.20, 'ACC follow mode fraction unexpectedly low.');

% Snapshot verification (t = 12.0 s)
assert(numel(res_cbf.snapshot.dets) == 2, ...
    'Expected 2 CA-CFAR detections in t=12.0 s snapshot.');

%% 2. End-to-end integration check with MUSIC AoA backend (0..15 s)
cfg_mus = cfg;
cfg_mus.sim.T_end = 15.0;
res_mus = run_full_acc_demo(cfg_mus, aoa_method='music', show_plot=false, verbose=false);
assert(res_mus.metrics.t_cutin_acq_s > 5.0 && res_mus.metrics.t_cutin_acq_s < 6.0, ...
    'MUSIC end-to-end cut-in acquisition failed.');
assert(res_mus.metrics.min_gap_m > 25.0, 'MUSIC end-to-end safety gap check failed.');
assert(res_mus.metrics.rmse_y_m < 0.30, 'MUSIC end-to-end lateral RMSE too large.');

fprintf('Stage 8 End-to-End Integration passed all checks.\n');
fprintf('  CBF (25s): acq=%.2fs, min_gap=%.2fm, RMSE=(%.3fm, %.3fm, %.3fm/s), %.2f ms/frame\n', ...
    m.t_cutin_acq_s, m.min_gap_m, m.rmse_x_m, m.rmse_y_m, m.rmse_vx_mps, m.mean_frame_time_ms);
fprintf('  MUSIC (15s): acq=%.2fs, min_gap=%.2fm, RMSE_y=%.3fm\n', ...
    res_mus.metrics.t_cutin_acq_s, res_mus.metrics.min_gap_m, res_mus.metrics.rmse_y_m);
