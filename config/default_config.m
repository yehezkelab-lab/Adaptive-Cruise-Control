function cfg = default_config()
    % --- Simulation ---
    cfg.sim.dt = 0.05;              % 50 ms frame step (20 Hz radar update)
    cfg.sim.T_end = 25.0;           % Total simulation time [s]

    % --- Road & Environment (Stage 1) ---
    cfg.road.num_lanes = 3;
    cfg.road.lane_width = 3.5;      % [m] (Lane centers: -3.5, 0, +3.5)

    % --- 77 GHz FMCW Radar (Stage 2) ---
    cfg.radar.c = 3e8;
    cfg.radar.fc = 77e9;            % 77 GHz
    cfg.radar.lambda = cfg.radar.c / cfg.radar.fc; % ~3.90 mm
    cfg.radar.B = 1e9;              % 1 GHz bandwidth -> dR = 0.15 m
    cfg.radar.Tc = 50e-6;           % 50 us chirp duration
    cfg.radar.S = cfg.radar.B / cfg.radar.Tc; % 20 THz/s
    cfg.radar.fs = 20e6;            % 20 MHz ADC sampling rate
    cfg.radar.num_chirps = 64;      % Chirps per CPI frame
    cfg.radar.num_tx = 2;           % MIMO Tx antennas
    cfg.radar.num_rx = 4;           % MIMO Rx antennas

    % --- Ego Vehicle & ACC (Stages 6-7) ---
    cfg.ego.v_set = 25.0;           % Target cruise speed [m/s] (90 km/h)
    cfg.acc.d0 = 5.0;               % Standstill safety gap [m]
    cfg.acc.time_headway = 1.5;     % Time headway [s]
    cfg.acc.a_max = 2.5;            % Max acceleration [m/s^2]
    cfg.acc.a_min = -5.0;           % Max braking [m/s^2]
end