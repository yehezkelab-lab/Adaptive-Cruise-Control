function [targets, aoa_info] = estimate_aoa_mimo(detections, cfg, opts)
%ESTIMATE_AOA_MIMO MIMO virtual array mapping and AoA estimation (CBF / MUSIC).
%   [targets, aoa_info] = estimate_aoa_mimo(detections) uses default_config().
%   [targets, aoa_info] = estimate_aoa_mimo(detections, cfg, Name=Value) maps
%   each detection's virtual-Rx spatial snapshot onto the MIMO virtual ULA,
%   estimates Angle of Arrival (AoA) via Conventional Beamforming ('cbf') or
%   Forward-Backward Spatially Smoothed MUSIC ('music'), and computes target
%   azimuth angle and ego-frame Cartesian position (x_m, y_m).
%
%   Inputs:
%       detections      - Struct array from process_range_doppler (must have .rx_vector)
%       cfg             - Config struct from default_config() (optional)
%
%   Name-Value Options:
%       method              - 'cbf' or 'music' (default: 'cbf')
%       angle_limits_deg    - [min_deg, max_deg] scan range (default: [-90, 90])
%       angle_step_deg      - Angular scan grid step [deg] (default: 0.25)
%       spatial_window      - 'rect', 'hann', 'hamming', or 'blackman' for CBF (default: 'rect')
%       max_sources_per_bin - Max AoA peaks extracted per RD bin (default: 1)
%       num_sources         - Fixed source count for MUSIC, or [] for auto (default: [])
%       subarray_len        - Subarray size for FBSS MUSIC, or [] for auto (default: [])
%       min_peak_sep_deg    - Minimum angular separation between peaks [deg] (default: 4.0)
%       sidelobe_thresh_db  - Peak acceptance window below bin max [dB] (default: 8.0)
%       tx_pos_lambda       - Optional custom Tx element positions in wavelengths
%       rx_pos_lambda       - Optional custom Rx element positions in wavelengths
%
%   Outputs:
%       targets         - Struct array with original detection fields plus:
%                         theta_rad, theta_deg, x_m, y_m, aoa_method,
%                         aoa_peak_db, detection_idx, num_aoa_sources
%       aoa_info        - Struct with virtual_array mapping, angle grids, and spectra

    arguments
        detections struct = struct([])
        cfg struct = struct()
        opts.method (1,1) string {mustBeMember(opts.method, ["cbf", "music"])} = "cbf"
        opts.angle_limits_deg (1,2) double = [-90.0, 90.0]
        opts.angle_step_deg (1,1) double {mustBePositive} = 0.25
        opts.spatial_window (1,1) string {mustBeMember(opts.spatial_window, ["rect", "hann", "hamming", "blackman"])} = "rect"
        opts.max_sources_per_bin (1,1) double {mustBeInteger, mustBePositive} = 1
        opts.num_sources double = []
        opts.subarray_len double = []
        opts.min_peak_sep_deg (1,1) double {mustBeNonnegative} = 4.0
        opts.sidelobe_thresh_db (1,1) double {mustBePositive} = 8.0
        opts.tx_pos_lambda double = []
        opts.rx_pos_lambda double = []
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    if opts.angle_limits_deg(1) >= opts.angle_limits_deg(2)
        error('estimate_aoa_mimo:InvalidAngleLimits', ...
            'angle_limits_deg(1) must be strictly less than angle_limits_deg(2).');
    end
    if ~isempty(opts.num_sources)
        validateattributes(opts.num_sources, {'double'}, {'scalar', 'integer', 'positive'});
    end
    if ~isempty(opts.subarray_len)
        validateattributes(opts.subarray_len, {'double'}, {'scalar', 'integer', 'positive'});
    end

    % 1. Build MIMO virtual array mapping
    v_array = build_mimo_virtual_array(cfg.radar, opts.tx_pos_lambda, opts.rx_pos_lambda);

    % 2. Build angular scan grid and steering matrix A [M x N_ang]
    angle_grid_deg = opts.angle_limits_deg(1) : opts.angle_step_deg : opts.angle_limits_deg(2);
    angle_grid_rad = deg2rad(angle_grid_deg);
    sin_grid = sin(angle_grid_rad);

    % Steering convention matches simulate_fmcw_frame: exp(-j*2*pi*(d_v/lambda)*sin(theta))
    steering_full = exp(-1j * 2.0 * pi * (v_array.virtual_pos_lambda * sin_grid));

    w_spatial = make_spatial_window(v_array.num_unique, opts.spatial_window);
    n_ang = numel(angle_grid_deg);
    n_det = numel(detections);

    targets = init_target_struct();
    spectra_linear = zeros(n_det, n_ang);
    spectra_db = zeros(n_det, n_ang);

    for idx = 1:n_det
        det = detections(idx);
        rx_raw = det.rx_vector;

        % Map raw MIMO channels onto sorted virtual ULA snapshot
        x_virt = map_rx_to_virtual_ula(rx_raw, v_array);

        if opts.method == "cbf"
            spec_lin = compute_cbf_spectrum(x_virt, steering_full, w_spatial);
            max_k = opts.max_sources_per_bin;
        else
            [spec_lin, n_src_est] = compute_music_spectrum( ...
                x_virt, v_array.virtual_pos_lambda, sin_grid, ...
                opts.num_sources, opts.max_sources_per_bin, opts.subarray_len);
            if ~isempty(opts.num_sources)
                max_k = opts.num_sources;
            else
                max_k = min(opts.max_sources_per_bin, n_src_est);
            end
        end

        spec_peak = max(max(spec_lin), eps);
        spec_norm_db = 10.0 * log10(max(spec_lin, eps) / spec_peak);
        spectra_linear(idx, :) = spec_lin;
        spectra_db(idx, :) = spec_norm_db;

        % Extract peak angle(s) with parabolic sub-grid refinement
        [pk_thetas_deg, pk_vals_db] = extract_aoa_peaks( ...
            spec_norm_db, angle_grid_deg, max_k, ...
            opts.min_peak_sep_deg, opts.sidelobe_thresh_db);

        n_found = numel(pk_thetas_deg);
        range_m = get_field_or_default(det, 'range_m', NaN);

        for s_idx = 1:n_found
            theta_deg = pk_thetas_deg(s_idx);
            theta_rad = deg2rad(theta_deg);
            if isnan(range_m)
                x_m = NaN;
                y_m = NaN;
            else
                x_m = range_m * cos(theta_rad);
                y_m = range_m * sin(theta_rad);
            end

            t_entry = struct( ...
                'range_m',         range_m, ...
                'vr_mps',          get_field_or_default(det, 'vr_mps', NaN), ...
                'fb_hz',           get_field_or_default(det, 'fb_hz', NaN), ...
                'fd_hz',           get_field_or_default(det, 'fd_hz', NaN), ...
                'r_bin',           get_field_or_default(det, 'r_bin', NaN), ...
                'd_bin',           get_field_or_default(det, 'd_bin', NaN), ...
                'peak_power',      get_field_or_default(det, 'peak_power', NaN), ...
                'noise_power',     get_field_or_default(det, 'noise_power', NaN), ...
                'snr_linear',      get_field_or_default(det, 'snr_linear', NaN), ...
                'snr_db',          get_field_or_default(det, 'snr_db', NaN), ...
                'rx_vector',       rx_raw, ...
                'theta_rad',       theta_rad, ...
                'theta_deg',       theta_deg, ...
                'x_m',             x_m, ...
                'y_m',             y_m, ...
                'aoa_method',      char(opts.method), ...
                'aoa_peak_db',     10.0 * log10(spec_peak) + pk_vals_db(s_idx), ...
                'detection_idx',   idx, ...
                'num_aoa_sources', n_found ...
            );
            targets(end + 1) = t_entry; %#ok<AGROW>
        end
    end

    aoa_info = struct( ...
        'method',          char(opts.method), ...
        'angle_grid_deg',  angle_grid_deg, ...
        'angle_grid_rad',  angle_grid_rad, ...
        'spectra_linear',  spectra_linear, ...
        'spectra_db',      spectra_db, ...
        'virtual_array',   v_array ...
    );
end

function v_array = build_mimo_virtual_array(r, tx_pos_lambda, rx_pos_lambda)
%BUILD_MIMO_VIRTUAL_ARRAY Map Tx x Rx physical elements to sorted virtual ULA positions.
    num_tx = r.num_tx;
    num_rx = r.num_rx;

    if isempty(tx_pos_lambda)
        tx_pos_lambda = (0:(num_tx - 1)) * (0.5 * num_rx);
    else
        tx_pos_lambda = reshape(tx_pos_lambda, 1, []);
        num_tx = numel(tx_pos_lambda);
    end

    if isempty(rx_pos_lambda)
        rx_pos_lambda = (0:(num_rx - 1)) * 0.5;
    else
        rx_pos_lambda = reshape(rx_pos_lambda, 1, []);
        num_rx = numel(rx_pos_lambda);
    end

    num_channels = num_tx * num_rx;
    raw_pos_lambda = zeros(num_channels, 1);
    tx_idx = zeros(num_channels, 1);
    rx_idx = zeros(num_channels, 1);

    k = 1;
    for itx = 1:num_tx
        for irx = 1:num_rx
            raw_pos_lambda(k) = tx_pos_lambda(itx) + rx_pos_lambda(irx);
            tx_idx(k) = itx;
            rx_idx(k) = irx;
            k = k + 1;
        end
    end

    [sorted_pos, sort_order] = sort(raw_pos_lambda, 'ascend');
    % Group overlapping virtual elements (within numerical tolerance) by averaging
    tol = 1e-9;
    [unique_pos, ~, group_ids] = uniquetol(sorted_pos, tol);
    num_unique = numel(unique_pos);

    aperture_lambda = max(unique_pos) - min(unique_pos);
    if aperture_lambda > 0
        beamwidth_3db_deg = rad2deg(0.886 / (aperture_lambda + 0.5));
    else
        beamwidth_3db_deg = 180.0;
    end

    v_array = struct( ...
        'num_tx',             num_tx, ...
        'num_rx',             num_rx, ...
        'num_virtual_rx',     num_channels, ...
        'num_unique',         num_unique, ...
        'tx_pos_lambda',      tx_pos_lambda, ...
        'rx_pos_lambda',      rx_pos_lambda, ...
        'raw_pos_lambda',     raw_pos_lambda, ...
        'tx_idx',             tx_idx, ...
        'rx_idx',             rx_idx, ...
        'sort_order',         sort_order, ...
        'group_ids',          group_ids, ...
        'virtual_pos_lambda', unique_pos, ...
        'virtual_pos_m',      unique_pos * r.lambda, ...
        'beamwidth_3db_deg',  beamwidth_3db_deg ...
    );
end

function x_virt = map_rx_to_virtual_ula(rx_raw, v_array)
%MAP_RX_TO_VIRTUAL_ULA Reorder and optionally combine co-located MIMO virtual channels.
    if size(rx_raw, 1) == 1 && size(rx_raw, 2) > 1
        rx_raw = rx_raw.';
    end

    if size(rx_raw, 1) ~= v_array.num_virtual_rx
        error('estimate_aoa_mimo:ChannelCountMismatch', ...
            'Expected %d virtual Rx channels, got %d.', ...
            v_array.num_virtual_rx, size(rx_raw, 1));
    end

    x_sorted = rx_raw(v_array.sort_order, :);
    if v_array.num_unique == v_array.num_virtual_rx
        x_virt = x_sorted;
        return;
    end

    n_snap = size(x_sorted, 2);
    x_virt = complex(zeros(v_array.num_unique, n_snap));
    for g = 1:v_array.num_unique
        x_virt(g, :) = mean(x_sorted(v_array.group_ids == g, :), 1);
    end
end

function spec_lin = compute_cbf_spectrum(x_virt, steering_full, w_spatial)
%COMPUTE_CBF_SPECTRUM Conventional Bartlett beamforming spatial power spectrum.
    % Weight vector norm is constant across steering angles
    w_norm = sqrt(sum(w_spatial.^2));
    x_weighted = x_virt .* w_spatial;
    beam_resp = (steering_full' * x_weighted) / w_norm;
    spec_lin = mean(abs(beam_resp).^2, 2).';
end

function [spec_lin, n_src_est] = compute_music_spectrum(x_virt, pos_lambda, sin_grid, num_sources, max_sources, subarray_len)
%COMPUTE_MUSIC_SPECTRUM FBSS-MUSIC pseudospectrum for single- or multi-snapshot data.
    [M, n_snap] = size(x_virt);

    % Check uniform spacing; FBSS requires a uniform grid
    diffs = diff(pos_lambda);
    is_ula = numel(diffs) >= 1 && all(abs(diffs - diffs(1)) < 1e-6);

    if is_ula && (n_snap == 1 || isempty(subarray_len) || subarray_len < M)
        if isempty(subarray_len)
            if M >= 4
                L = max(3, floor(0.75 * M));
            else
                L = M;
            end
        else
            L = min(max(2, subarray_len), M);
        end
        R_cov = build_fbss_covariance(x_virt, L);
        pos_sub = pos_lambda(1:L);
    else
        L = M;
        R_cov = (x_virt * x_virt') / max(n_snap, 1);
        R_cov = 0.5 * (R_cov + R_cov');
        pos_sub = pos_lambda;
    end

    [V, D] = eig(R_cov);
    eig_vals = real(diag(D));
    [eig_vals, order] = sort(eig_vals, 'descend');
    V = V(:, order);
    eig_vals = max(eig_vals, 0.0);

    max_possible = max(1, L - 1);
    if ~isempty(num_sources)
        n_src_est = min(num_sources, max_possible);
    else
        n_src_est = estimate_source_count(eig_vals, min(max_sources, max_possible));
    end

    U_noise = V(:, (n_src_est + 1):end);
    A_sub = exp(-1j * 2.0 * pi * (pos_sub * sin_grid));
    proj = U_noise' * A_sub;
    denom = max(sum(abs(proj).^2, 1), 1e-12);
    spec_lin = 1.0 ./ denom;
end

function R_fb = build_fbss_covariance(x_virt, L)
%BUILD_FBSS_COVARIANCE Forward-Backward Spatially Smoothed covariance matrix.
    [M, n_snap] = size(x_virt);
    P = M - L + 1;
    R_f = complex(zeros(L, L));
    for s = 1:n_snap
        xs = x_virt(:, s);
        for p = 1:P
            sub = xs(p:(p + L - 1));
            R_f = R_f + (sub * sub');
        end
    end
    R_f = R_f / (P * n_snap);
    J = fliplr(eye(L));
    R_b = J * conj(R_f) * J;
    R_fb = 0.5 * (R_f + R_b);
    R_fb = 0.5 * (R_fb + R_fb');
end

function n_src = estimate_source_count(eig_vals, max_k)
%ESTIMATE_SOURCE_COUNT Estimate active sources from smoothed eigenvalue spectrum.
    if max_k <= 1 || numel(eig_vals) <= 2
        n_src = 1;
        return;
    end

    % Estimate noise floor from trailing eigenvalues (beyond max_k)
    tail = eig_vals((max_k + 1):end);
    noise_floor = max(median(tail), eig_vals(end));
    noise_floor = max(noise_floor, eig_vals(1) * 1e-12);

    n_src = 1;
    for k = 2:max_k
        % Require significant margin over both the noise floor and dominant eigenvalue dynamic floor
        if eig_vals(k) > 8.0 * noise_floor && eig_vals(k) > 0.005 * eig_vals(1)
            n_src = k;
        else
            break;
        end
    end
end

function [pk_thetas_deg, pk_vals_db] = extract_aoa_peaks(spec_db, angle_grid_deg, max_k, min_sep_deg, thresh_db)
%EXTRACT_AOA_PEAKS Find up to max_k local maxima with parabolic sub-grid refinement.
    n_ang = numel(spec_db);

    % Find all local maxima (including endpoints if strictly dominant, though interior preferred)
    is_peak = false(1, n_ang);
    if n_ang >= 3
        is_peak(2:(n_ang - 1)) = ...
            spec_db(2:(n_ang - 1)) >= spec_db(1:(n_ang - 2)) & ...
            spec_db(2:(n_ang - 1)) >  spec_db(3:n_ang);
    end

    cand_idx = find(is_peak);
    if isempty(cand_idx)
        [~, best_idx] = max(spec_db);
        cand_idx = best_idx;
    end

    % Sort candidates by descending spectrum level
    [~, sort_idx] = sort(spec_db(cand_idx), 'descend');
    cand_idx = cand_idx(sort_idx);

    top_db = spec_db(cand_idx(1));
    step_deg = angle_grid_deg(2) - angle_grid_deg(1);

    pk_thetas_deg = [];
    pk_vals_db = [];

    for i = 1:numel(cand_idx)
        idx = cand_idx(i);
        val_db = spec_db(idx);

        if numel(pk_thetas_deg) >= 1 && (top_db - val_db) > thresh_db
            break;
        end

        % Sub-grid parabolic interpolation in dB
        delta = 0.0;
        if idx > 1 && idx < n_ang
            y_m = spec_db(idx - 1);
            y_0 = spec_db(idx);
            y_p = spec_db(idx + 1);
            denom = y_m - 2.0 * y_0 + y_p;
            if denom < -1e-12
                delta = max(-0.5, min(0.5, 0.5 * (y_m - y_p) / denom));
            end
        end

        theta_est = angle_grid_deg(idx) + delta * step_deg;

        if isempty(pk_thetas_deg) || all(abs(pk_thetas_deg - theta_est) >= min_sep_deg)
            pk_thetas_deg(end + 1) = theta_est; %#ok<AGROW>
            pk_vals_db(end + 1) = val_db; %#ok<AGROW>
        end

        if numel(pk_thetas_deg) >= max_k
            break;
        end
    end
end

function w = make_spatial_window(n, kind)
%MAKE_SPATIAL_WINDOW Generate a unit-RMS column window for spatial beamforming.
    if n <= 1 || kind == "rect"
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
    end
    w = w / sqrt(mean(w.^2));
end

function val = get_field_or_default(s, field_name, default_val)
%GET_FIELD_OR_DEFAULT Safely retrieve optional field from detection struct.
    if isfield(s, field_name)
        val = s.(field_name);
    else
        val = default_val;
    end
end

function s = init_target_struct()
%INIT_TARGET_STRUCT Empty target struct schema returned by estimate_aoa_mimo.
    s = struct( ...
        'range_m',         {}, ...
        'vr_mps',          {}, ...
        'fb_hz',           {}, ...
        'fd_hz',           {}, ...
        'r_bin',           {}, ...
        'd_bin',           {}, ...
        'peak_power',      {}, ...
        'noise_power',     {}, ...
        'snr_linear',      {}, ...
        'snr_db',          {}, ...
        'rx_vector',       {}, ...
        'theta_rad',       {}, ...
        'theta_deg',       {}, ...
        'x_m',             {}, ...
        'y_m',             {}, ...
        'aoa_method',      {}, ...
        'aoa_peak_db',     {}, ...
        'detection_idx',   {}, ...
        'num_aoa_sources', {} ...
    );
end
