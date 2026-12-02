function [detections, rd_out] = process_range_doppler(if_cube, cfg, opts)
%PROCESS_RANGE_DOPPLER Windowing, 2D Range-Doppler FFT, CA-CFAR, and peak extraction.
%   [detections, rd_out] = process_range_doppler(if_cube) uses default_config().
%   [detections, rd_out] = process_range_doppler(if_cube, cfg, Name=Value) processes
%   a complex IF beat cube [num_samples x num_chirps x num_virtual_rx] into a
%   non-coherently combined Range-Doppler power map, applies 2D CA-CFAR detection,
%   extracts local peak detections with sub-bin parabolic interpolation, and
%   estimates each target's SNR and virtual-Rx spatial snapshot.
%
%   Inputs:
%       if_cube         - Complex array [num_samples, num_chirps, num_virtual_rx]
%       cfg             - Config struct from default_config() (optional)
%
%   Name-Value Options:
%       range_window    - 'blackmanharris', 'blackman', 'hamming', 'hann', or 'rect' (default: 'blackmanharris')
%       doppler_window  - 'blackmanharris', 'blackman', 'hamming', 'hann', or 'rect' (default: 'blackmanharris')
%       n_fft_range     - Range FFT size (default: 2^nextpow2(num_samples))
%       n_fft_doppler   - Doppler FFT size (default: 2^nextpow2(num_chirps))
%       guard_cells     - [guard_r, guard_d] half-widths (default: [3, 3])
%       train_cells     - [train_r, train_d] half-widths (default: [6, 4])
%       pfa             - Desired false alarm probability for CA-CFAR (default: 1e-7)
%       nms_radius      - [nms_r, nms_d] local maximum half-widths (default: [3, 3])
%       min_range_m     - Minimum detection range to ignore near-DC [m] (default: 0.5)
%
%   Outputs:
%       detections      - Struct array sorted by descending snr_db
%       rd_out          - Struct containing RD cube, power map, CFAR maps, and axes

    arguments
        if_cube double
        cfg struct = struct()
        opts.range_window (1,1) string {mustBeMember(opts.range_window, ["blackmanharris", "blackman", "hamming", "hann", "rect"])} = "blackmanharris"
        opts.doppler_window (1,1) string {mustBeMember(opts.doppler_window, ["blackmanharris", "blackman", "hamming", "hann", "rect"])} = "blackmanharris"
        opts.n_fft_range double = []
        opts.n_fft_doppler double = []
        opts.guard_cells (1,2) double {mustBeInteger, mustBeNonnegative} = [3, 3]
        opts.train_cells (1,2) double {mustBeInteger, mustBePositive} = [6, 4]
        opts.pfa (1,1) double {mustBePositive, mustBeLessThan(opts.pfa, 1)} = 1e-7
        opts.nms_radius (1,2) double {mustBeInteger, mustBePositive} = [3, 3]
        opts.min_range_m (1,1) double {mustBeNonnegative} = 0.5
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    r = cfg.radar;
    [num_samples, num_chirps, num_rx_ch] = size(if_cube);

    if isempty(opts.n_fft_range)
        n_fft_r = 2^nextpow2(num_samples);
    else
        n_fft_r = opts.n_fft_range;
    end
    if isempty(opts.n_fft_doppler)
        n_fft_d = 2^nextpow2(num_chirps);
    else
        n_fft_d = opts.n_fft_doppler;
    end

    % 1. Construct 2D window normalized to unit RMS power gain per sample
    w_r = make_window(num_samples, opts.range_window);
    w_d = make_window(num_chirps, opts.doppler_window).';
    w_2d = w_r * w_d;
    w_2d = w_2d / sqrt(mean(w_2d(:).^2));

    % 2. Range FFT + Doppler FFT across all virtual Rx channels
    fft_scale = 1.0 / sqrt(double(num_samples) * double(num_chirps));
    rd_cube = complex(zeros(n_fft_r, n_fft_d, num_rx_ch));
    for ch = 1:num_rx_ch
        x_win = if_cube(:, :, ch) .* w_2d;
        rd_cube(:, :, ch) = fftshift(fft2(x_win, n_fft_r, n_fft_d), 2) * fft_scale;
    end

    % 3. Non-coherent Range-Doppler power map
    rd_map = sum(abs(rd_cube).^2, 3);
    rd_map_db = 10.0 * log10(rd_map + eps);

    % Frequency, range, and velocity axes
    df_r = r.fs / n_fft_r;
    df_d = (1.0 / r.Tc) / n_fft_d;
    fb_axis = (0:(n_fft_r - 1)) * df_r;
    fd_axis = (-n_fft_d / 2 : n_fft_d / 2 - 1) * df_d;
    range_axis = fb_axis * r.c / (2.0 * r.S);
    velocity_axis = fd_axis * r.lambda / 2.0;

    % 4. 2D CA-CFAR detection
    [cfar_mask, noise_map, threshold_map, alpha_cfar] = run_ca_cfar_2d( ...
        rd_map, num_rx_ch, opts.guard_cells, opts.train_cells, opts.pfa);

    % Mask out near-DC bins below min_range_m
    cfar_mask(range_axis < opts.min_range_m, :) = false;

    % 5. Peak extraction (2D NMS) + sub-bin interpolation + SNR estimation
    detections = extract_peaks( ...
        rd_map, rd_cube, noise_map, cfar_mask, ...
        fb_axis, fd_axis, df_r, df_d, r, opts.nms_radius);

    rd_out = struct( ...
        'rd_cube',       rd_cube, ...
        'rd_map',        rd_map, ...
        'rd_map_db',     rd_map_db, ...
        'noise_map',     noise_map, ...
        'threshold_map', threshold_map, ...
        'cfar_mask',     cfar_mask, ...
        'alpha_cfar',    alpha_cfar, ...
        'range_axis',    range_axis, ...
        'velocity_axis', velocity_axis, ...
        'fb_axis',       fb_axis, ...
        'fd_axis',       fd_axis ...
    );
end

function w = make_window(n, kind)
%MAKE_WINDOW Generate a column window vector without toolbox dependencies.
    if n == 1 || kind == "rect"
        w = ones(n, 1);
        return;
    end
    idx = (0:(n - 1)).';
    phase = 2.0 * pi * idx / (n - 1);
    switch kind
        case "hann"
            w = 0.5 * (1.0 - cos(phase));
        case "hamming"
            w = 0.54 - 0.46 * cos(phase);
        case "blackman"
            w = 0.42 - 0.50 * cos(phase) + 0.08 * cos(2.0 * phase);
        case "blackmanharris"
            w = 0.35875 - 0.48829 * cos(phase) + 0.14128 * cos(2.0 * phase) - 0.01168 * cos(3.0 * phase);
    end
end

function [cfar_mask, noise_map, threshold_map, alpha] = run_ca_cfar_2d(rd_map, num_rx_ch, guard, train, pfa)
%RUN_CA_CFAR_2D 2D Cell-Averaging CFAR with circular Doppler wrap and F-exact alpha.
    [n_r, n_d] = size(rd_map);
    gr = guard(1);
    gd = guard(2);
    tr = train(1);
    td = train(2);
    hr = gr + tr;
    hd = gd + td;

    % Build hollow rectangular training kernel (1 in training ring, 0 in guard+CUT)
    kernel = ones(2 * hr + 1, 2 * hd + 1);
    kernel((tr + 1):(tr + 2 * gr + 1), (td + 1):(td + 2 * gd + 1)) = 0.0;
    n_train_nominal = sum(kernel(:));

    % Circularly wrap Doppler columns so targets near +/- v_max have full training support
    if hd > 0
        rd_pad = [rd_map(:, (n_d - hd + 1):n_d), rd_map, rd_map(:, 1:hd)];
        ones_pad = ones(n_r, n_d + 2 * hd);
    else
        rd_pad = rd_map;
        ones_pad = ones(n_r, n_d);
    end

    sum_pad = conv2(rd_pad, kernel, 'same');
    cnt_pad = conv2(ones_pad, kernel, 'same');

    sum_train = sum_pad(:, (hd + 1):(hd + n_d));
    cnt_train = cnt_pad(:, (hd + 1):(hd + n_d));

    noise_map = sum_train ./ max(cnt_train, 1.0);

    % Exact CA-CFAR threshold factor for K non-coherently summed channels
    alpha = compute_cfar_alpha(n_train_nominal, num_rx_ch, pfa);

    threshold_map = alpha * noise_map;
    cfar_mask = rd_map > threshold_map;
end

function alpha = compute_cfar_alpha(n_train, K, pfa)
%COMPUTE_CFAR_ALPHA Exact CA-CFAR multiplier for Gamma(K, 1) under H0.
%   P(T > alpha) = betainc(N / (N + alpha), N * K, K) = pfa.
    if K == 1
        alpha = n_train * (pfa^(-1.0 / n_train) - 1.0);
        return;
    end
    lo = 1.0;
    hi = n_train * (pfa^(-1.0 / n_train) - 1.0);
    for iter = 1:60
        mid = 0.5 * (lo + hi);
        p_mid = betainc(n_train / (n_train + mid), n_train * K, K);
        if p_mid > pfa
            lo = mid;
        else
            hi = mid;
        end
    end
    alpha = 0.5 * (lo + hi);
end

function detections = extract_peaks(rd_map, rd_cube, noise_map, cfar_mask, fb_axis, fd_axis, df_r, df_d, r, nms_radius)
%EXTRACT_PEAKS Non-maximum suppression, sub-bin parabolic interpolation, and SNR.
    detections = struct( ...
        'range_m',     {}, ...
        'vr_mps',      {}, ...
        'fb_hz',       {}, ...
        'fd_hz',       {}, ...
        'r_bin',       {}, ...
        'd_bin',       {}, ...
        'peak_power',  {}, ...
        'noise_power', {}, ...
        'snr_linear',  {}, ...
        'snr_db',      {}, ...
        'rx_vector',   {} ...
    );

    [n_r, n_d] = size(rd_map);
    [cand_r, cand_d] = find(cfar_mask);
    if isempty(cand_r)
        return;
    end

    nr = nms_radius(1);
    nd = nms_radius(2);
    rd_log = log10(rd_map + eps);

    for k = 1:numel(cand_r)
        ri = cand_r(k);
        di = cand_d(k);
        val = rd_map(ri, di);

        r_lo = max(1, ri - nr);
        r_hi = min(n_r, ri + nr);
        d_offsets = (-nd):nd;
        d_nbrs = mod((di - 1) + d_offsets, n_d) + 1;

        patch = rd_map(r_lo:r_hi, d_nbrs);
        if val < max(patch(:))
            continue;
        end

        % Tie-breaker: keep only the first linear index if exact duplicates exist in patch
        [max_r_local, max_c_local] = find(patch == val, 1, 'first');
        if (r_lo + max_r_local - 1) ~= ri || d_nbrs(max_c_local) ~= di
            continue;
        end

        % Sub-bin parabolic interpolation in log-power
        delta_r = 0.0;
        if ri > 1 && ri < n_r
            y_m = rd_log(ri - 1, di);
            y_0 = rd_log(ri,     di);
            y_p = rd_log(ri + 1, di);
            denom = y_m - 2.0 * y_0 + y_p;
            if denom < -1e-12
                delta_r = max(-0.5, min(0.5, 0.5 * (y_m - y_p) / denom));
            end
        end

        di_m = mod(di - 2, n_d) + 1;
        di_p = mod(di,     n_d) + 1;
        y_dm = rd_log(ri, di_m);
        y_d0 = rd_log(ri, di);
        y_dp = rd_log(ri, di_p);
        denom_d = y_dm - 2.0 * y_d0 + y_dp;
        delta_d = 0.0;
        if denom_d < -1e-12
            delta_d = max(-0.5, min(0.5, 0.5 * (y_dm - y_dp) / denom_d));
        end

        fb_hz = fb_axis(ri) + delta_r * df_r;
        fd_hz = fd_axis(di) + delta_d * df_d;
        vr_mps = fd_hz * r.lambda / 2.0;
        range_m = (fb_hz - fd_hz) * r.c / (2.0 * r.S);

        n_pow = max(noise_map(ri, di), eps);
        snr_lin = max((val - n_pow) / n_pow, eps);
        snr_db = 10.0 * log10(snr_lin);

        detections(end + 1) = struct( ... %#ok<AGROW>
            'range_m',     range_m, ...
            'vr_mps',      vr_mps, ...
            'fb_hz',       fb_hz, ...
            'fd_hz',       fd_hz, ...
            'r_bin',       ri, ...
            'd_bin',       di, ...
            'peak_power',  val, ...
            'noise_power', n_pow, ...
            'snr_linear',  snr_lin, ...
            'snr_db',      snr_db, ...
            'rx_vector',   squeeze(rd_cube(ri, di, :)) ...
        );
    end

    if ~isempty(detections)
        [~, order] = sort([detections.snr_db], 'descend');
        detections = detections(order);
    end
end
