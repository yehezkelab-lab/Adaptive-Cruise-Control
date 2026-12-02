function [ax_cmd, acc_state, acc_info] = compute_acc_control(ego_state, lead_target, acc_state, cfg, opts)
%COMPUTE_ACC_CONTROL Longitudinal ACC controller (cruise + headway following).
%   [ax_cmd, acc_state, acc_info] = compute_acc_control(ego_state, lead_target)
%   computes the ego longitudinal acceleration command [m/s^2] using
%   default_config().
%   [ax_cmd, acc_state, acc_info] = compute_acc_control(ego_state, lead_target, acc_state, cfg, Name=Value)
%   switches smoothly between cruise speed control and constant-time-headway
%   distance keeping, with jerk limiting and [a_min, a_max] saturation.
%
%   Inputs:
%       ego_state   - Ego vehicle struct (with .vx) or scalar ego speed [m/s]
%       lead_target - Selected lead struct from select_lead_vehicle, or []
%       acc_state   - Persistent controller state struct (pass [] on frame 1)
%       cfg         - Config struct from default_config() (optional)
%
%   Name-Value Options:
%       dt                  - Control time step [s] (default: cfg.sim.dt)
%       v_set               - Cruise target speed [m/s] (default: cfg.ego.v_set)
%       d0                  - Standstill safety gap [m] (default: cfg.acc.d0)
%       time_headway        - Constant time headway [s] (default: cfg.acc.time_headway)
%       a_max               - Max acceleration [m/s^2] (default: cfg.acc.a_max)
%       a_min               - Max braking decel [m/s^2] (default: cfg.acc.a_min)
%       k_cruise            - Cruise velocity proportional gain [1/s] (default: 0.60)
%       k_d                 - Spacing error gain [1/s^2] (default: 0.30)
%       k_v                 - Relative velocity gain [1/s] (default: 0.65)
%       jerk_max_up         - Max positive jerk [m/s^3] (default: 3.0)
%       jerk_max_down       - Max normal braking jerk [m/s^3] (default: 5.0)
%       jerk_emergency_down - Max urgent braking jerk [m/s^3] (default: 12.0)
%
%   Outputs:
%       ax_cmd      - Commanded longitudinal acceleration [m/s^2]
%       acc_state   - Updated persistent state struct for next step
%       acc_info    - Diagnostic struct (mode, spacing error, a_cruise, a_follow, ttc)

    arguments
        ego_state
        lead_target = []
        acc_state = []
        cfg struct = struct()
        opts.dt double = []
        opts.v_set double = []
        opts.d0 double = []
        opts.time_headway double = []
        opts.a_max double = []
        opts.a_min double = []
        opts.k_cruise (1,1) double {mustBePositive} = 0.60
        opts.k_d (1,1) double {mustBePositive} = 0.30
        opts.k_v (1,1) double {mustBePositive} = 0.65
        opts.jerk_max_up (1,1) double {mustBePositive} = 3.0
        opts.jerk_max_down (1,1) double {mustBePositive} = 5.0
        opts.jerk_emergency_down (1,1) double {mustBePositive} = 12.0
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    dt = pick_opt_or_cfg(opts.dt, cfg.sim.dt);
    v_set = pick_opt_or_cfg(opts.v_set, cfg.ego.v_set);
    d0 = pick_opt_or_cfg(opts.d0, cfg.acc.d0);
    tau_h = pick_opt_or_cfg(opts.time_headway, cfg.acc.time_headway);
    a_max = pick_opt_or_cfg(opts.a_max, cfg.acc.a_max);
    a_min = pick_opt_or_cfg(opts.a_min, cfg.acc.a_min);

    validateattributes(dt, {'double'}, {'scalar', 'positive', 'finite'});

    if isstruct(ego_state)
        v_ego = double(ego_state.vx);
    else
        v_ego = double(ego_state);
    end

    if isempty(acc_state) || ~isstruct(acc_state) || ~isfield(acc_state, 'prev_ax')
        if isstruct(ego_state) && isfield(ego_state, 'ax') && ~isempty(ego_state.ax)
            init_ax = double(ego_state.ax);
        else
            init_ax = 0.0;
        end
        acc_state = struct( ...
            'prev_ax',      init_ax, ...
            'prev_mode',    'cruise', ...
            'prev_lead_id', [], ...
            'frame_count',  0 ...
        );
    end
    acc_state.frame_count = acc_state.frame_count + 1;

    % 1. Cruise speed control law
    a_cruise = opts.k_cruise * (v_set - v_ego);

    % 2. Distance-keeping / headway control law when lead target exists
    has_lead = isstruct(lead_target) && ~isempty(lead_target);
    if has_lead
        x_gap = double(lead_target.x_m);
        v_rel = double(lead_target.vx_mps);
        d_desired = d0 + tau_h * max(v_ego, 0.0);
        d_error = x_gap - d_desired;

        a_follow = opts.k_d * d_error + opts.k_v * v_rel;

        if isfield(lead_target, 'id') && ~isempty(lead_target.id)
            lead_id = lead_target.id;
        else
            lead_id = 1;
        end

        if v_rel < -1e-3
            ttc_s = -x_gap / v_rel;
        else
            ttc_s = inf;
        end

        % Smooth upper-bounded min-select prevents overspeeding past v_set
        if a_follow < a_cruise
            mode = 'follow';
            ax_unclamped = a_follow;
        else
            mode = 'cruise';
            ax_unclamped = a_cruise;
        end
    else
        d_desired = NaN;
        d_error = NaN;
        a_follow = NaN;
        lead_id = [];
        ttc_s = inf;
        mode = 'cruise';
        ax_unclamped = a_cruise;
    end

    % 3. Acceleration saturation
    ax_sat = max(a_min, min(a_max, ax_unclamped));

    % 4. Smooth jerk limiting (allow faster braking onset during urgent cut-ins)
    is_urgent = has_lead && ((d_error < -4.0) || (ttc_s < 3.0) || (ax_sat <= 0.6 * a_min));
    if is_urgent
        j_down = opts.jerk_emergency_down;
    else
        j_down = opts.jerk_max_down;
    end

    ax_lo = acc_state.prev_ax + (-j_down) * dt;
    ax_hi = acc_state.prev_ax + opts.jerk_max_up * dt;

    ax_cmd = max(ax_lo, min(ax_hi, ax_sat));
    ax_cmd = max(a_min, min(a_max, ax_cmd));
    jerk_limited = abs(ax_cmd - ax_sat) > 1e-9;

    % Avoid commanding negative acceleration if already at standstill and stopped
    if v_ego <= 1e-3 && ax_cmd < 0.0
        ax_cmd = 0.0;
    end

    acc_state.prev_ax = ax_cmd;
    acc_state.prev_mode = mode;
    acc_state.prev_lead_id = lead_id;

    acc_info = struct( ...
        'mode',         mode, ...
        'v_ego',        v_ego, ...
        'v_set',        v_set, ...
        'a_cruise',     a_cruise, ...
        'a_follow',     a_follow, ...
        'a_unclamped',  ax_unclamped, ...
        'd_desired',    d_desired, ...
        'd_error',      d_error, ...
        'lead_id',      lead_id, ...
        'ttc_s',        ttc_s, ...
        'jerk_limited', jerk_limited ...
    );
end

function val = pick_opt_or_cfg(opt_val, cfg_val)
%PICK_OPT_OR_CFG Return opt_val when non-empty, otherwise cfg_val.
    if isempty(opt_val)
        val = cfg_val;
    else
        val = opt_val;
    end
end
