# 77 GHz MIMO FMCW Radar & Adaptive Cruise Control (ACC)

![77 GHz FMCW Radar ACC Live Simulation](acc_demo.gif)

End-to-end MATLAB simulation and live 2D road animation of a closed-loop 77 GHz MIMO FMCW automotive radar perception and Adaptive Cruise Control (ACC) pipeline, from raw IF beat-signal synthesis through longitudinal vehicle control.

## Pipeline Architecture (Stages 1–8)

1. **Environment & Highway Kinematics** (`src/env/create_vehicle.m`, `src/env/step_environment.m`, `scenarios/scenario_cut_in.m`, `scenarios/scenario_double_cut_in_hard_brake.m`)
   - 3-lane highway (`lane_width = 3.5 m`, lane centers `-3.5, 0, +3.5 m`) supporting minimum-jerk lane changes, piecewise-constant acceleration segments, and custom `function_handle` multi-maneuver profiles (`dt = 0.05 s`).
2. **77 GHz MIMO FMCW Radar Signal Model** (`src/radar/simulate_fmcw_frame.m`)
   - Complex IF beat-signal cube `[1000 x 64 x 8]` (`fc = 77 GHz`, `B = 1 GHz` -> `dR = 0.15 m`, `Tc = 50 us`, `fs = 20 MHz` -> `R_max = 150.0 m`, `64` chirps -> `v_max = 19.48 m/s`, `2 Tx x 4 Rx` = `8` virtual ULA elements at `lambda/2` spacing) with range-Doppler coupling, `1/R^2 * sqrt(RCS)` amplitude scaling, and circular complex AWGN.
3. **Range-Doppler DSP & 2D CA-CFAR** (`src/dsp/process_range_doppler.m`)
   - 2D Blackman-Harris windowing, 2D FFT (`1024 x 64`), non-coherent Rx channel integration, circular-Doppler 2D CA-CFAR (`P_fa = 1e-7`, exact multi-channel `betainc` threshold factor), 2D NMS, and parabolic sub-bin interpolation.
4. **MIMO Virtual Array & AoA Estimation** (`src/aoa/estimate_aoa_mimo.m`)
   - Maps `Tx x Rx` channels to sorted virtual ULA positions and estimates azimuth `theta_deg` and ego-frame Cartesian coordinates `(x_m, y_m)` using Conventional Beamforming (`'cbf'`) or Forward-Backward Spatially Smoothed MUSIC (`'music'`).
5. **Multi-Target EKF Tracking** (`src/tracking/track_targets_kalman.m`)
   - Tracks `[x_m; vx_mps; y_m; vy_mps]` using a constant-velocity prediction model (compensated by `ego_ax`) and Joseph-form EKF updates over `[range_m; theta_rad; vr_mps]`, Mahalanobis-gated Munkres assignment, `M`-of-`N` (`3/4`) confirmation, coasting (`max_misses = 5`), and tentative clutter pruning.
6. **Target Selection & Cut-In Handover** (`src/selection/select_lead_vehicle.m`)
   - Filters confirmed tracks to the ego lane (`±0.48 * lane_width` = `±1.68 m` entry gate, `±0.60 * lane_width` = `±2.10 m` hysteresis exit), rejects adjacent-lane traffic, prevents longitudinal tie chatter, and performs predictive cut-in handover (`±0.90 * lane_width` = `±3.15 m` watch corridor, `0.8 s` lookahead).
7. **ACC Longitudinal Control** (`src/control/compute_acc_control.m`)
   - Smoothly blends cruise speed control (`v_set = 25.0 m/s` = `90.0 km/h`) and constant-time-headway following (`d_desired = 5.0 + 1.5 * v_ego`), bounded by `[a_min, a_max] = [-5.0, +2.5] m/s^2` with jerk limiting (`3.0 / 5.0 / 12.0 m/s^3`).
8. **End-to-End Summary & Live 2D Road Animation** (`src/viz/run_full_acc_demo.m`, `live_road_view.m`)
   - `run_full_acc_demo.m` executes the 25 s baseline scenario and generates a 4-panel summary figure.
   - `live_road_view.m` runs the full 8-stage closed-loop loop in real time with a 3-panel live visualization (2D ego-frame highway view, lateral offset & cut-in thresholds, and speed/acceleration/braking timeline).

## Repository Layout

```text
fmcw-radar-acc/
├── live_road_view.m
├── config/
│   └── default_config.m
├── scenarios/
│   ├── scenario_cut_in.m
│   └── scenario_double_cut_in_hard_brake.m
├── src/
│   ├── env/        (create_vehicle.m, step_environment.m)
│   ├── radar/      (simulate_fmcw_frame.m)
│   ├── dsp/        (process_range_doppler.m)
│   ├── aoa/        (estimate_aoa_mimo.m)
│   ├── tracking/   (track_targets_kalman.m)
│   ├── selection/  (select_lead_vehicle.m)
│   ├── control/    (compute_acc_control.m)
│   └── viz/        (run_full_acc_demo.m)
└── tests/
    ├── test_stage1_env.m
    ├── test_stage2_radar.m
    ├── test_stage3_dsp.m
    ├── test_stage4_aoa.m
    ├── test_stage5_tracking.m
    ├── test_stage6_selection.m
    ├── test_stage7_acc.m
    └── test_stage8_integration.m
```

## Running the Live View, Demo & Tests

From the `fmcw-radar-acc/` directory in MATLAB (R2022a+ recommended; tested on R2024a):

```matlab
% 1. Run the live 2D road animation (45 s multi-phase scenario)
live_road_view

% 2. Run the 25 s summary demo (4-panel figure + metrics)
addpath('src/viz');
results = run_full_acc_demo();
% Optional MUSIC AoA backend or figure export:
results = run_full_acc_demo(aoa_method='music', save_figure_path='acc_summary.png');
```

Run the full stage and integration test suite:

```matlab
tests = { ...
    'tests/test_stage1_env.m', 'tests/test_stage2_radar.m', ...
    'tests/test_stage3_dsp.m', 'tests/test_stage4_aoa.m', ...
    'tests/test_stage5_tracking.m', 'tests/test_stage6_selection.m', ...
    'tests/test_stage7_acc.m', 'tests/test_stage8_integration.m'};
for i = 1:numel(tests)
    run(tests{i});
end
```

## Scenarios & Telemetry Conventions

### Scenarios
- **`scenarios/scenario_cut_in.m` (25 s)**: Baseline 3-lane highway cut-in scenario used by `run_full_acc_demo` and the `tests/` suite.
- **`scenarios/scenario_double_cut_in_hard_brake.m` (45 s, 900 frames)**: Multi-phase test scenario used by `live_road_view.m`:
  1. **Phase 1 (`0–4.5 s`, Cruise & Edge Drift)**: Ego cruises at `90.0 km/h` (`25.0 m/s`) while Car 2 (`id=2`, right lane) drifts smoothly toward the lane boundary (`-3.5 -> -2.15 m`, `|vy| <= 0.35 m/s`) without entering Ego's `±1.68 m` gate.
  2. **Phase 2 (`4.5–16.5 s`, Slow Cut-In & In-Lane Sway)**: Car 1 (`id=1`, left lane) executes a slow `6.0 s` cut-in, decelerates to `64.8 km/h` (`18.0 m/s`), and oscillates laterally (`±0.60 m`) inside Ego's lane to verify steady lead holding without longitudinal confusion.
  3. **Phase 3 (`16.5–21.0 s`, Clear Right & Re-Accelerate)**: Car 1 exits cleanly into the right lane at moderate speed (`~72–77 km/h`) as an obstacle ahead of Car 2; Ego accelerates back toward `90.0 km/h`.
  4. **Phase 4 (`20.6–31.0 s`, High-Speed Overtake Cut-In Inside `d_desired`)**: Car 2 accelerates behind Car 1 up to `~111.1 km/h` (`30.87 m/s`), cuts into Ego's center lane inside Ego's forbidden headway zone (`gap < d_desired`), passes Car 1, and then decelerates back to `~81.6 km/h` and returns to the right lane ahead of Car 1.
  5. **Phase 5 (`33.5–45.0 s`, Small-Target Motorcycle Test)**: Target 3 (`id=3`, `2.1 × 0.85 m`, `rcs_dbsm = -3.0 dBsm`) cuts in from the left lane and slows (`77.4 -> 64.8 km/h`) to exercise low-RCS detection, tracking, and ACC following.

### Units & Visualization Conventions
- **SI internally, `km/h` on screen**: All physics, radar synthesis, EKF states, target selection, and ACC control operate in SI units (`m`, `m/s`, `m/s^2`). `live_road_view.m` converts displayed speeds to `km/h` (`* 3.6`) and displays acceleration in both `m/s^2` and `km/h/s` (`ax_cmd * 3.6`) across the top HUD, EGO label, and speed/acceleration plot.
- **Display-only camera surge**: `live_road_view.m` applies a low-pass-filtered camera pan (`cam_shift_x` driven by `ax_cmd`) strictly to `XLim` so Ego visually rocks back under braking and surges forward under acceleration while all physical coordinates, radar rings, FOV rays, `gap`, and `d_desired` remain exact.

## Key Engineering Observations & Trade-Offs

- **Speed-dependent `d_desired` & fast vs. slow cut-ins**: Because `d_desired = 5.0 + 1.5 * v_ego` scales linearly with Ego speed (`~32 m` at `65 km/h` vs. `42.5 m` at `90 km/h`), ACC spacing error depends strongly on current speed. Under `a_follow = 0.30 * (gap - d_desired) + 0.65 * v_rel`, a slow/braking cut-in (`v_rel < 0`) compounds negative spacing and velocity errors into heavy braking (up to `-5.0 m/s^2`), whereas a high-speed overtaking cut-in inside `d_desired` (`v_rel > 0`) partially offsets negative spacing error with positive relative speed, producing a brief corrective brake (`-2.59 m/s^2`) followed by smooth recovery once the overtaker pulls ahead.
- **Radar FOV endfire ambiguity & range aliasing**: On a `lambda/2` virtual ULA, steering vectors at `-90°` and `+90°` endfire are identical, which can mirror-flip targets passing near `x_rel = 0` under noise. Using `fov_deg = 140°` (`±70°`) and `angle_limits_deg = [-75, 75]` in `live_road_view.m` prevents endfire mirroring while keeping `180°` defaults intact for unit tests. Targets beyond `R_max = fs * c / (2 * S) = 150.0 m` also alias modulo `fs` back to short ranges in the Range-Doppler FFT, so scenario traffic is kept within `R < 150 m`.
- **Small-target detection & lateral sway resilience**: The `-3.0 dBsm` motorcycle is consistently detected and tracked (`~44–56 dB` SNR vs. `~54–78 dB` for cars), while the `±1.68 m` ego-lane gate and `±2.10 m` hysteresis prevent flicker during adjacent-lane drift and in-lane lateral sway.
