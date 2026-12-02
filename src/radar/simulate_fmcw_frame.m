function [if_cube, radar_meta] = simulate_fmcw_frame(env, cfg, opts)
%SIMULATE_FMCW_FRAME Generate a 77 GHz FMCW MIMO IF beat signal cube for one frame.
%   [if_cube, radar_meta] = simulate_fmcw_frame(env) uses default_config().
%   [if_cube, radar_meta] = simulate_fmcw_frame(env, cfg, Name=Value) generates
%   the complex baseband IF signal cube [num_samples x num_chirps x num_virtual_rx]
%   from ground-truth targets in env using exact propagation delay, Doppler shift,
%   1/R^2 * sqrt(RCS) amplitude scaling, and circular complex AWGN.
%
%   Inputs:
%       env         - Environment struct containing .ego, .targets, and .t
%       cfg         - Configuration struct from default_config() (optional)
%
%   Name-Value Options:
%       noise_power  - Complex AWGN variance per sample (default: 0.01)
%       enable_noise - Logical flag to add AWGN (default: true)
%       fov_deg      - Forward radar horizontal FOV in degrees (default: 180.0)
%       rng_seed     - Optional RNG seed for reproducible noise (default: [])
%
%   Outputs:
%       if_cube     - Complex double array [num_samples, num_chirps, num_virtual_rx]
%       radar_meta  - Struct with radar parameters, axes, and target ground truth

    arguments
        env (1,1) struct
        cfg struct = struct()
        opts.noise_power (1,1) double {mustBeNonnegative} = 0.01
        opts.enable_noise (1,1) logical = true
        opts.fov_deg (1,1) double {mustBePositive} = 180.0
        opts.rng_seed = []
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    r = cfg.radar;
    c = r.c;
    fc = r.fc;
    lambda = r.lambda;
    B = r.B;
    Tc = r.Tc;
    S = r.S;
    fs = r.fs;
    num_chirps = r.num_chirps;
    num_tx = r.num_tx;
    num_rx = r.num_rx;

    num_samples = round(fs * Tc);
    num_virtual_rx = num_tx * num_rx;

    % Fast-time, slow-time, and virtual ULA element positions (lambda/2 spacing)
    fast_time = (0:(num_samples - 1)) / fs;
    slow_time = (0:(num_chirps - 1)) * Tc;
    virtual_rx_pos = (0:(num_virtual_rx - 1)) * (lambda / 2.0);

    t_f = reshape(fast_time, num_samples, 1, 1);
    t_m = reshape(slow_time, 1, num_chirps, 1);
    d_v = reshape(virtual_rx_pos, 1, 1, num_virtual_rx);

    if_cube = complex(zeros(num_samples, num_chirps, num_virtual_rx));

    % Reference normalization for radar equation scaling: A = 1 at R=50 m, RCS=10 dBsm
    R_ref = 50.0;
    sigma_ref = 10.0;

    ego = env.ego;
    cos_psi = cos(ego.psi);
    sin_psi = sin(ego.psi);
    half_fov_rad = deg2rad(opts.fov_deg / 2.0);

    truth_list = struct( ...
        'id',          {}, ...
        'range',       {}, ...
        'vr',          {}, ...
        'azimuth_rad', {}, ...
        'azimuth_deg', {}, ...
        'fb_range',    {}, ...
        'fd_doppler',  {}, ...
        'fb_total',    {}, ...
        'amplitude',   {}, ...
        'rcs_dbsm',    {} ...
    );

    if isfield(env, 'targets') && ~isempty(env.targets)
        for idx = 1:numel(env.targets)
            tgt = env.targets(idx);

            % Relative position & velocity in world frame
            dx = tgt.x - ego.x;
            dy = tgt.y - ego.y;
            dvx = tgt.vx - ego.vx;
            dvy = tgt.vy - ego.vy;

            % Transform relative position into ego body frame
            x_rel =  dx * cos_psi + dy * sin_psi;
            y_rel = -dx * sin_psi + dy * cos_psi;

            R0 = hypot(x_rel, y_rel);
            if R0 <= 1e-3
                continue;
            end

            theta = atan2(y_rel, x_rel);
            if abs(theta) > half_fov_rad
                continue;
            end

            % Radial velocity (range rate dR/dt; positive = moving away)
            vr = (dx * dvx + dy * dvy) / R0;

            % Radar cross section and 1/R^2 amplitude scaling
            sigma = 10.0^(tgt.rcs_dbsm / 10.0);
            amp = sqrt(sigma / sigma_ref) * (R_ref / R0)^2;

            % Exact two-way propagation delay across fast-time, slow-time, and virtual Rx
            tau = (2.0 * (R0 + vr * (t_m + t_f)) - d_v * sin(theta)) / c;

            % Dechirped complex baseband IF phase: phi = 2*pi*(fc*tau + S*tau*t_f - 0.5*S*tau^2)
            phase = 2.0 * pi * (fc * tau + S * tau .* t_f - 0.5 * S * tau.^2);
            if_cube = if_cube + amp * exp(1j * phase);

            % Analytical frequencies for verification and downstream truth matching
            fb_range = 2.0 * S * R0 / c;
            fd_doppler = 2.0 * vr / lambda;

            truth_list(end + 1) = struct( ... %#ok<AGROW>
                'id',          tgt.id, ...
                'range',       R0, ...
                'vr',          vr, ...
                'azimuth_rad', theta, ...
                'azimuth_deg', rad2deg(theta), ...
                'fb_range',    fb_range, ...
                'fd_doppler',  fd_doppler, ...
                'fb_total',    fb_range + fd_doppler, ...
                'amplitude',   amp, ...
                'rcs_dbsm',    tgt.rcs_dbsm ...
            );
        end
    end

    % Add circular complex AWGN
    effective_noise = 0.0;
    if opts.enable_noise && opts.noise_power > 0.0
        effective_noise = opts.noise_power;
        sigma_iq = sqrt(effective_noise / 2.0);
        if isempty(opts.rng_seed)
            noise = sigma_iq * (randn(size(if_cube)) + 1j * randn(size(if_cube)));
        else
            stream = RandStream('mt19937ar', 'Seed', opts.rng_seed);
            noise = sigma_iq * (randn(stream, size(if_cube)) + 1j * randn(stream, size(if_cube)));
        end
        if_cube = if_cube + noise;
    end

    radar_meta = struct( ...
        't',              env.t, ...
        'fs',             fs, ...
        'fc',             fc, ...
        'B',              B, ...
        'Tc',             Tc, ...
        'S',              S, ...
        'lambda',         lambda, ...
        'c',              c, ...
        'num_samples',    num_samples, ...
        'num_chirps',     num_chirps, ...
        'num_tx',         num_tx, ...
        'num_rx',         num_rx, ...
        'num_virtual_rx', num_virtual_rx, ...
        'fast_time',      fast_time, ...
        'slow_time',      slow_time, ...
        'virtual_rx_pos', virtual_rx_pos, ...
        'dR',             c / (2.0 * B), ...
        'R_max',          fs * c / (2.0 * S), ...
        'dv',             lambda / (2.0 * num_chirps * Tc), ...
        'v_max',          lambda / (4.0 * Tc), ...
        'noise_power',    effective_noise, ...
        'targets',        truth_list ...
    );
end
