function [confirmed_tracks, tracker, track_info] = track_targets_kalman(tracker, measurements, dt, cfg, opts)
%TRACK_TARGETS_KALMAN Multi-target EKF tracking with gated assignment & life cycle.
%   [confirmed_tracks, tracker, track_info] = track_targets_kalman(tracker, measurements)
%   updates the multi-target tracker for one radar frame using default_config().
%   Pass tracker = [] on the first frame to initialize tracker state.
%
%   State vector per track (ego-relative coordinates):
%       x = [x_m; vx_mps; y_m; vy_mps]
%   Measurement model (polar + radial Doppler, or 2D polar if vr_mps is NaN):
%       z = [range_m; theta_rad; vr_mps]
%
%   Inputs:
%       tracker         - Tracker state struct (pass [] or struct() on frame 1)
%       measurements    - Struct array from estimate_aoa_mimo (may be empty)
%       dt              - Frame time step [s] (default: cfg.sim.dt)
%       cfg             - Config struct from default_config() (optional)
%
%   Name-Value Options:
%       sigma_r             - Range measurement std [m] (default: 0.20)
%       sigma_theta_deg     - Azimuth measurement std [deg] (default: 0.50)
%       sigma_vr            - Radial velocity measurement std [m/s] (default: 0.25)
%       sigma_ax            - Longitudinal process accel std [m/s^2] (default: 2.5)
%       sigma_ay            - Lateral process accel std [m/s^2] (default: 1.5)
%       gate_threshold      - Chi-squared Mahalanobis gate (default: 16.27)
%       confirm_hits        - Hits required within confirm_window (default: 3)
%       confirm_window      - Window length for M-of-N confirmation (default: 4)
%       max_misses          - Max consecutive misses for confirmed tracks (default: 5)
%       tentative_max_misses- Max consecutive misses for tentative tracks (default: 2)
%       ego_ax              - Known ego longitudinal acceleration [m/s^2] (default: 0.0)
%       ego_ay              - Known ego lateral acceleration [m/s^2] (default: 0.0)
%
%   Outputs:
%       confirmed_tracks    - Struct array of currently active confirmed tracks
%       tracker             - Updated persistent tracker struct for next frame
%       track_info          - Per-frame diagnostics (associations, life-cycle IDs)

    arguments
        tracker = []
        measurements struct = struct([])
        dt double = []
        cfg struct = struct()
        opts.sigma_r (1,1) double {mustBePositive} = 0.20
        opts.sigma_theta_deg (1,1) double {mustBePositive} = 0.50
        opts.sigma_vr (1,1) double {mustBePositive} = 0.25
        opts.sigma_ax (1,1) double {mustBePositive} = 2.5
        opts.sigma_ay (1,1) double {mustBePositive} = 1.5
        opts.gate_threshold (1,1) double {mustBePositive} = 16.27
        opts.confirm_hits (1,1) double {mustBeInteger, mustBePositive} = 3
        opts.confirm_window (1,1) double {mustBeInteger, mustBePositive} = 4
        opts.max_misses (1,1) double {mustBeInteger, mustBePositive} = 5
        opts.tentative_max_misses (1,1) double {mustBeInteger, mustBePositive} = 2
        opts.ego_ax (1,1) double = 0.0
        opts.ego_ay (1,1) double = 0.0
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end
    if isempty(dt)
        dt = cfg.sim.dt;
    end
    validateattributes(dt, {'double'}, {'scalar', 'positive', 'finite'});

    if opts.confirm_hits > opts.confirm_window
        error('track_targets_kalman:InvalidConfirmationRule', ...
            'confirm_hits (%d) cannot exceed confirm_window (%d).', ...
            opts.confirm_hits, opts.confirm_window);
    end

    if isempty(tracker) || ~isstruct(tracker) || ~isfield(tracker, 'tracks')
        tracker = init_tracker_state();
    end

    tracker.frame_count = tracker.frame_count + 1;

    % 1. Predict all existing tracks forward by dt
    F = [1.0, dt,  0.0, 0.0; ...
         0.0, 1.0, 0.0, 0.0; ...
         0.0, 0.0, 1.0, dt;  ...
         0.0, 0.0, 0.0, 1.0];

    q_dt4 = 0.25 * dt^4;
    q_dt3 = 0.50 * dt^3;
    q_dt2 = dt^2;
    Qx = (opts.sigma_ax^2) * [q_dt4, q_dt3; q_dt3, q_dt2];
    Qy = (opts.sigma_ay^2) * [q_dt4, q_dt3; q_dt3, q_dt2];
    Q = blkdiag(Qx, Qy);

    u_ego = [0.5 * opts.ego_ax * dt^2; opts.ego_ax * dt; ...
             0.5 * opts.ego_ay * dt^2; opts.ego_ay * dt];

    n_tracks = numel(tracker.tracks);
    for i = 1:n_tracks
        x_pred = F * tracker.tracks(i).x - u_ego;
        P_pred = F * tracker.tracks(i).P * F' + Q;
        P_pred = 0.5 * (P_pred + P_pred');
        tracker.tracks(i).x = x_pred;
        tracker.tracks(i).P = P_pred;
    end

    % 2. Standardize measurements into polar + Doppler vectors
    n_meas = numel(measurements);
    meas_std = parse_measurements(measurements);
    sigma_theta_rad = deg2rad(opts.sigma_theta_deg);
    R_3d = diag([opts.sigma_r^2, sigma_theta_rad^2, opts.sigma_vr^2]);
    R_2d = diag([opts.sigma_r^2, sigma_theta_rad^2]);

    % 3. Two-stage gated global data association (confirmed first, then tentative)
    is_conf = false(1, n_tracks);
    for i = 1:n_tracks
        is_conf(i) = strcmp(tracker.tracks(i).status, 'confirmed');
    end
    conf_idx = find(is_conf);
    tent_idx = find(~is_conf);

    track_to_meas = zeros(1, n_tracks);
    meas_used = false(1, n_meas);

    if ~isempty(conf_idx) && n_meas > 0
        avail_meas = find(~meas_used);
        match_conf = associate_track_subset( ...
            tracker.tracks(conf_idx), meas_std(avail_meas), ...
            R_3d, R_2d, opts.gate_threshold);
        for k = 1:numel(conf_idx)
            if match_conf(k) > 0
                m_global = avail_meas(match_conf(k));
                track_to_meas(conf_idx(k)) = m_global;
                meas_used(m_global) = true;
            end
        end
    end

    if ~isempty(tent_idx) && any(~meas_used)
        avail_meas = find(~meas_used);
        match_tent = associate_track_subset( ...
            tracker.tracks(tent_idx), meas_std(avail_meas), ...
            R_3d, R_2d, opts.gate_threshold);
        for k = 1:numel(tent_idx)
            if match_tent(k) > 0
                m_global = avail_meas(match_tent(k));
                track_to_meas(tent_idx(k)) = m_global;
                meas_used(m_global) = true;
            end
        end
    end

    % 4. Kalman update for hits, coasting for misses, and M-of-N confirmation
    confirmed_ids = [];
    deleted_ids = [];
    keep_mask = true(1, n_tracks);
    associations = zeros(0, 2);

    for i = 1:n_tracks
        trk = tracker.tracks(i);
        trk.age = trk.age + 1;
        m_idx = track_to_meas(i);

        if m_idx > 0
            [trk.x, trk.P] = ekf_update(trk.x, trk.P, meas_std(m_idx), R_3d, R_2d);
            trk.hits = trk.hits + 1;
            trk.consecutive_misses = 0;
            trk.is_coasted = false;
            trk.snr_db = meas_std(m_idx).snr_db;
            trk.hit_history = update_hit_history(trk.hit_history, true, opts.confirm_window);
            associations(end + 1, :) = [trk.id, m_idx]; %#ok<AGROW>

            if strcmp(trk.status, 'tentative') && sum(trk.hit_history) >= opts.confirm_hits
                trk.status = 'confirmed';
                confirmed_ids(end + 1) = trk.id; %#ok<AGROW>
            end
        else
            trk.misses = trk.misses + 1;
            trk.consecutive_misses = trk.consecutive_misses + 1;
            trk.is_coasted = true;
            trk.hit_history = update_hit_history(trk.hit_history, false, opts.confirm_window);

            if strcmp(trk.status, 'tentative')
                if trk.consecutive_misses >= opts.tentative_max_misses || ...
                        (trk.age >= opts.confirm_window && sum(trk.hit_history) < opts.confirm_hits)
                    keep_mask(i) = false;
                    deleted_ids(end + 1) = trk.id; %#ok<AGROW>
                end
            else
                if trk.consecutive_misses >= opts.max_misses
                    keep_mask(i) = false;
                    deleted_ids(end + 1) = trk.id; %#ok<AGROW>
                end
            end
        end

        trk = sync_derived_fields(trk);
        tracker.tracks(i) = trk;
    end

    tracker.tracks = tracker.tracks(keep_mask);

    % 5. Initiate new tentative tracks on unassigned measurements
    unassigned_meas_idx = find(~meas_used);
    initiated_ids = [];

    for k = 1:numel(unassigned_meas_idx)
        m_idx = unassigned_meas_idx(k);
        new_trk = create_track_from_meas( ...
            tracker.next_id, meas_std(m_idx), opts, sigma_theta_rad);
        tracker.next_id = tracker.next_id + 1;
        tracker.tracks(end + 1) = new_trk; %#ok<AGROW>
        initiated_ids(end + 1) = new_trk.id; %#ok<AGROW>
    end

    % 6. Extract confirmed tracks for downstream selection & control
    is_conf_out = false(1, numel(tracker.tracks));
    for i = 1:numel(tracker.tracks)
        is_conf_out(i) = strcmp(tracker.tracks(i).status, 'confirmed');
    end
    confirmed_tracks = tracker.tracks(is_conf_out);
    tentative_tracks = tracker.tracks(~is_conf_out);

    track_info = struct( ...
        'frame_count',         tracker.frame_count, ...
        'associations',        associations, ...
        'initiated_ids',       initiated_ids, ...
        'confirmed_ids',       confirmed_ids, ...
        'deleted_ids',         deleted_ids, ...
        'unassigned_meas_idx', unassigned_meas_idx, ...
        'num_confirmed',       numel(confirmed_tracks), ...
        'num_tentative',       numel(tentative_tracks), ...
        'tentative_tracks',    tentative_tracks, ...
        'all_tracks',          tracker.tracks ...
    );
end

function tracker = init_tracker_state()
%INIT_TRACKER_STATE Create an empty persistent multi-target tracker struct.
    tracker = struct( ...
        'tracks',      init_track_struct(), ...
        'next_id',     1, ...
        'frame_count', 0 ...
    );
end

function s = init_track_struct()
%INIT_TRACK_STRUCT Empty track struct schema.
    s = struct( ...
        'id',                 {}, ...
        'status',             {}, ...
        'x',                  {}, ...
        'P',                  {}, ...
        'x_m',                {}, ...
        'vx_mps',             {}, ...
        'y_m',                {}, ...
        'vy_mps',             {}, ...
        'range_m',            {}, ...
        'theta_rad',          {}, ...
        'theta_deg',          {}, ...
        'vr_mps',             {}, ...
        'snr_db',             {}, ...
        'age',                {}, ...
        'hits',               {}, ...
        'misses',             {}, ...
        'consecutive_misses', {}, ...
        'is_coasted',         {}, ...
        'hit_history',        {} ...
    );
end

function meas_std = parse_measurements(measurements)
%PARSE_MEASUREMENTS Normalize incoming Stage 4 detections into polar+Doppler records.
    n = numel(measurements);
    meas_std = repmat(struct( ...
        'range_m', 0.0, 'theta_rad', 0.0, 'vr_mps', NaN, ...
        'has_vr', false, 'snr_db', NaN), 1, n);

    for i = 1:n
        m = measurements(i);
        has_r = isfield(m, 'range_m') && ~isempty(m.range_m) && ~isnan(m.range_m);
        has_th = isfield(m, 'theta_rad') && ~isempty(m.theta_rad) && ~isnan(m.theta_rad);

        if has_r && has_th
            r_m = double(m.range_m);
            th_rad = wrap_to_pi(double(m.theta_rad));
        elseif isfield(m, 'x_m') && isfield(m, 'y_m')
            r_m = hypot(double(m.x_m), double(m.y_m));
            th_rad = atan2(double(m.y_m), double(m.x_m));
        else
            error('track_targets_kalman:InvalidMeasurement', ...
                'Each measurement must provide (range_m, theta_rad) or (x_m, y_m).');
        end

        has_vr = isfield(m, 'vr_mps') && ~isempty(m.vr_mps) && ~isnan(m.vr_mps);
        if has_vr
            vr = double(m.vr_mps);
        else
            vr = NaN;
        end

        if isfield(m, 'snr_db') && ~isempty(m.snr_db)
            snr_db = double(m.snr_db);
        else
            snr_db = NaN;
        end

        meas_std(i).range_m = r_m;
        meas_std(i).theta_rad = th_rad;
        meas_std(i).vr_mps = vr;
        meas_std(i).has_vr = has_vr;
        meas_std(i).snr_db = snr_db;
    end
end

function match_idx = associate_track_subset(tracks, meas_sub, R_3d, R_2d, gate_thresh)
%ASSOCIATE_TRACK_SUBSET Global minimum-cost Mahalanobis gated assignment.
    n_t = numel(tracks);
    n_m = numel(meas_sub);
    match_idx = zeros(1, n_t);
    if n_t == 0 || n_m == 0
        return;
    end

    big_cost = 1e6 * (1.0 + gate_thresh);
    cost_mat = big_cost * ones(n_t, n_m + n_t);

    for i = 1:n_t
        cost_mat(i, n_m + i) = gate_thresh;

        x_i = tracks(i).x;
        P_i = tracks(i).P;
        [z_pred_3, H_3] = measurement_model(x_i);
        S_3 = H_3 * P_i * H_3' + R_3d;
        S_3 = 0.5 * (S_3 + S_3');

        H_2 = H_3(1:2, :);
        S_2 = H_2 * P_i * H_2' + R_2d;
        S_2 = 0.5 * (S_2 + S_2');

        for j = 1:n_m
            mj = meas_sub(j);
            if mj.has_vr
                innov = [mj.range_m - z_pred_3(1); ...
                         wrap_to_pi(mj.theta_rad - z_pred_3(2)); ...
                         mj.vr_mps - z_pred_3(3)];
                d2 = real(innov' * (S_3 \ innov));
                eff_gate = gate_thresh;
            else
                innov = [mj.range_m - z_pred_3(1); ...
                         wrap_to_pi(mj.theta_rad - z_pred_3(2))];
                d2 = real(innov' * (S_2 \ innov));
                % Scale 3-DOF gate proportionally if radial velocity is absent
                eff_gate = gate_thresh * (2.0 / 3.0);
            end

            if d2 <= eff_gate
                cost_mat(i, j) = d2;
            end
        end
    end

    assign = solve_munkres_rect(cost_mat);
    for i = 1:n_t
        if assign(i) <= n_m && cost_mat(i, assign(i)) <= gate_thresh
            match_idx(i) = assign(i);
        end
    end
end

function [x_upd, P_upd] = ekf_update(x_pred, P_pred, mj, R_3d, R_2d)
%EKF_UPDATE Extended Kalman Filter measurement update (Joseph form).
    [z_pred_3, H_3] = measurement_model(x_pred);
    if mj.has_vr
        H = H_3;
        R = R_3d;
        innov = [mj.range_m - z_pred_3(1); ...
                 wrap_to_pi(mj.theta_rad - z_pred_3(2)); ...
                 mj.vr_mps - z_pred_3(3)];
    else
        H = H_3(1:2, :);
        R = R_2d;
        innov = [mj.range_m - z_pred_3(1); ...
                 wrap_to_pi(mj.theta_rad - z_pred_3(2))];
    end

    S = H * P_pred * H' + R;
    S = 0.5 * (S + S');
    K = (P_pred * H') / S;

    x_upd = x_pred + K * innov;
    I_KH = eye(4) - K * H;
    P_upd = I_KH * P_pred * I_KH' + K * R * K';
    P_upd = 0.5 * (P_upd + P_upd');
end

function [z_pred, H] = measurement_model(x)
%MEASUREMENT_MODEL Nonlinear polar+Doppler measurement h(x) and Jacobian H(x).
    px = x(1);
    vx = x(2);
    py = x(3);
    vy = x(4);

    r2 = px^2 + py^2;
    r_safe = max(sqrt(r2), 1e-4);
    r2_safe = r_safe^2;
    r3_safe = r_safe^3;

    theta = atan2(py, px);
    vr = (px * vx + py * vy) / r_safe;
    z_pred = [r_safe; theta; vr];

    cross_term = px * vy - py * vx;
    H = [ ...
        px / r_safe,                    0.0,         py / r_safe,                    0.0; ...
        -py / r2_safe,                  0.0,         px / r2_safe,                   0.0; ...
        -py * cross_term / r3_safe,     px / r_safe, px * cross_term / r3_safe,      py / r_safe ...
    ];
end

function trk = create_track_from_meas(id, mj, opts, sigma_theta_rad)
%CREATE_TRACK_FROM_MEAS Initialize a tentative track from an unassigned measurement.
    r_m = max(mj.range_m, 1e-3);
    th = mj.theta_rad;
    c_th = cos(th);
    s_th = sin(th);

    x0 = r_m * c_th;
    y0 = r_m * s_th;
    if mj.has_vr
        vx0 = mj.vr_mps * c_th;
        vy0 = mj.vr_mps * s_th;
        var_vr_init = opts.sigma_vr^2;
    else
        vx0 = 0.0;
        vy0 = 0.0;
        var_vr_init = 100.0;
    end

    % Transform polar position & radial/tangential velocity uncertainties into [x; vx; y; vy]
    J_pos = [c_th, -r_m * s_th; s_th, r_m * c_th];
    P_pos = J_pos * diag([opts.sigma_r^2, (r_m * sigma_theta_rad)^2]) * J_pos';

    % Tangential velocity is initially unobservable from a single snapshot
    var_vt_init = 16.0;
    J_vel = [c_th, -s_th; s_th, c_th];
    P_vel = J_vel * diag([var_vr_init, var_vt_init]) * J_vel';

    P0 = zeros(4, 4);
    P0([1, 3], [1, 3]) = P_pos;
    P0([2, 4], [2, 4]) = P_vel;
    P0 = 0.5 * (P0 + P0');

    trk = struct( ...
        'id',                 id, ...
        'status',             'tentative', ...
        'x',                  [x0; vx0; y0; vy0], ...
        'P',                  P0, ...
        'x_m',                x0, ...
        'vx_mps',             vx0, ...
        'y_m',                y0, ...
        'vy_mps',             vy0, ...
        'range_m',            r_m, ...
        'theta_rad',          th, ...
        'theta_deg',          rad2deg(th), ...
        'vr_mps',             mj.vr_mps, ...
        'snr_db',             mj.snr_db, ...
        'age',                1, ...
        'hits',               1, ...
        'misses',             0, ...
        'consecutive_misses', 0, ...
        'is_coasted',         false, ...
        'hit_history',        true ...
    );
    trk = sync_derived_fields(trk);
end

function trk = sync_derived_fields(trk)
%SYNC_DERIVED_FIELDS Update scalar Cartesian and polar fields from state vector x.
    px = trk.x(1);
    vx = trk.x(2);
    py = trk.x(3);
    vy = trk.x(4);
    r_m = hypot(px, py);
    th = atan2(py, px);

    trk.x_m = px;
    trk.vx_mps = vx;
    trk.y_m = py;
    trk.vy_mps = vy;
    trk.range_m = r_m;
    trk.theta_rad = th;
    trk.theta_deg = rad2deg(th);
    if r_m > 1e-4
        trk.vr_mps = (px * vx + py * vy) / r_m;
    else
        trk.vr_mps = 0.0;
    end
end

function hist = update_hit_history(hist, is_hit, win_len)
%UPDATE_HIT_HISTORY Append hit boolean and keep last win_len entries.
    hist = [hist, logical(is_hit)];
    if numel(hist) > win_len
        hist = hist((end - win_len + 1):end);
    end
end

function a = wrap_to_pi(a)
%WRAP_TO_PI Wrap angle in radians to [-pi, pi].
    a = mod(a + pi, 2.0 * pi) - pi;
end

function assign = solve_munkres_rect(cost_mat)
%SOLVE_MUNKRES_RECT Optimal rectangular Hungarian assignment for n_rows <= n_cols.
    [n_rows, n_cols] = size(cost_mat);
    C = cost_mat;

    % Step 1: Subtract row minima
    C = C - min(C, [], 2);

    % Step 2: Greedily star independent zeros
    starred = false(n_rows, n_cols);
    primed = false(n_rows, n_cols);
    row_cov = false(n_rows, 1);
    col_cov = false(1, n_cols);

    for r = 1:n_rows
        for c = 1:n_cols
            if C(r, c) <= 1e-12 && ~row_cov(r) && ~col_cov(c)
                starred(r, c) = true;
                row_cov(r) = true;
                col_cov(c) = true;
            end
        end
    end
    row_cov(:) = false;
    col_cov(:) = false;

    % Step 3: Cover columns with starred zeros
    col_cov = any(starred, 1);

    while sum(col_cov) < n_rows
        % Step 4: Find an uncovered zero and prime it
        [zr, zc] = find_uncovered_zero(C, row_cov, col_cov);
        while zr == 0
            % Step 6: Adjust matrix using minimum uncovered value
            uncov_vals = C(~row_cov, ~col_cov);
            min_val = min(uncov_vals(:));
            C(~row_cov, ~col_cov) = C(~row_cov, ~col_cov) - min_val;
            C(row_cov, col_cov) = C(row_cov, col_cov) + min_val;
            C(abs(C) < 1e-12) = 0.0;
            [zr, zc] = find_uncovered_zero(C, row_cov, col_cov);
        end

        primed(zr, zc) = true;
        star_col = find(starred(zr, :), 1);

        if isempty(star_col)
            % Step 5: Augment alternating path
            path = [zr, zc];
            while true
                star_row = find(starred(:, path(end, 2)), 1);
                if isempty(star_row)
                    break;
                end
                path(end + 1, :) = [star_row, path(end, 2)]; %#ok<AGROW>
                prime_col = find(primed(star_row, :), 1);
                path(end + 1, :) = [star_row, prime_col]; %#ok<AGROW>
            end

            for p = 1:size(path, 1)
                pr = path(p, 1);
                pc = path(p, 2);
                starred(pr, pc) = ~starred(pr, pc);
            end

            primed(:) = false;
            row_cov(:) = false;
            col_cov = any(starred, 1);
        else
            row_cov(zr) = true;
            col_cov(star_col) = false;
        end
    end

    assign = zeros(1, n_rows);
    for r = 1:n_rows
        c = find(starred(r, :), 1);
        if ~isempty(c)
            assign(r) = c;
        end
    end
end

function [zr, zc] = find_uncovered_zero(C, row_cov, col_cov)
%FIND_UNCOVERED_ZERO Locate first zero entry in uncovered rows and columns.
    zr = 0;
    zc = 0;
    uncov_r = find(~row_cov);
    uncov_c = find(~col_cov);
    if isempty(uncov_r) || isempty(uncov_c)
        return;
    end
    sub = C(uncov_r, uncov_c);
    [lr, lc] = find(sub <= 1e-12, 1, 'first');
    if ~isempty(lr)
        zr = uncov_r(lr);
        zc = uncov_c(lc);
    end
end
