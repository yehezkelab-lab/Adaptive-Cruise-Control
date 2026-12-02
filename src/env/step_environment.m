function env = step_environment(env, dt, ego_cmd)
%STEP_ENVIRONMENT Advance the simulation environment by one time step dt.
%   env = step_environment(env) uses env.dt and ego's current acceleration/maneuver.
%   env = step_environment(env, dt) overrides the time step [s].
%   env = step_environment(env, dt, ego_cmd) applies an external ego command:
%       - scalar: longitudinal acceleration ax [m/s^2]
%       - struct with fields .ax (and optionally .ay)
%       - empty []: follows ego's existing acceleration or maneuver

    arguments
        env (1,1) struct
        dt double = []
        ego_cmd = []
    end

    if isempty(dt)
        dt = env.dt;
    end
    validateattributes(dt, {'double'}, {'scalar', 'positive', 'finite'});

    t_now = env.t;

    % Step ego vehicle
    if ~isempty(ego_cmd)
        if isnumeric(ego_cmd) && isscalar(ego_cmd)
            env.ego.ax = double(ego_cmd);
        elseif isstruct(ego_cmd)
            if isfield(ego_cmd, 'ax')
                env.ego.ax = double(ego_cmd.ax);
            end
            if isfield(ego_cmd, 'ay')
                env.ego.ay = double(ego_cmd.ay);
            end
        else
            error('step_environment:InvalidEgoCmd', ...
                'ego_cmd must be empty, a scalar ax, or a struct with .ax/.ay.');
        end
        env.ego = integrate_kinematics(env.ego, env.ego.ax, env.ego.ay, dt);
    else
        env.ego = step_vehicle(env.ego, t_now, dt);
    end

    % Step all traffic vehicles
    if ~isempty(env.targets)
        for i = 1:numel(env.targets)
            env.targets(i) = step_vehicle(env.targets(i), t_now, dt);
        end
    end

    env.t = t_now + dt;
end

function veh = step_vehicle(veh, t_now, dt)
%STEP_VEHICLE Advance a single vehicle using its maneuver (if any) or kinematics.
    if isa(veh.maneuver, 'function_handle')
        veh = veh.maneuver(veh, t_now, dt);
        return;
    end

    ax_eff = veh.ax;
    ay_eff = veh.ay;
    handled_lat = false;

    if isstruct(veh.maneuver)
        % Longitudinal piecewise-constant acceleration segments: [t_start, t_end, ax]
        if isfield(veh.maneuver, 'accel_segments') && ~isempty(veh.maneuver.accel_segments)
            segs = veh.maneuver.accel_segments;
            ax_sum = 0.0;
            active_frac = 0.0;
            for k = 1:size(segs, 1)
                t0 = segs(k, 1);
                t1 = segs(k, 2);
                ax_seg = segs(k, 3);
                overlap = max(0.0, min(t_now + dt, t1) - max(t_now, t0));
                if overlap > 0
                    frac = overlap / dt;
                    ax_sum = ax_sum + ax_seg * frac;
                    active_frac = active_frac + frac;
                end
            end
            if active_frac > 0
                ax_eff = ax_sum;
            else
                ax_eff = 0.0;
            end
        end

        % Smooth minimum-jerk lateral lane change
        if isfield(veh.maneuver, 'lane_change') && ~isempty(veh.maneuver.lane_change)
            lc = veh.maneuver.lane_change;
            t_next = t_now + dt;
            if t_next > lc.t_start
                [y_new, vy_new, ay_new] = eval_min_jerk_lane_change(lc, t_next);
                veh.y = y_new;
                veh.vy = vy_new;
                veh.ay = ay_new;
                handled_lat = true;
            end
        end
    end

    if handled_lat
        [veh.x, veh.vx, veh.ax] = integrate_longitudinal(veh.x, veh.vx, ax_eff, dt);
        veh.psi = compute_heading(veh.vx, veh.vy, veh.psi);
    else
        veh = integrate_kinematics(veh, ax_eff, ay_eff, dt);
    end
end

function veh = integrate_kinematics(veh, ax, ay, dt)
%INTEGRATE_KINEMATICS Constant-acceleration 2D integration with non-negative vx.
    [veh.x, veh.vx, veh.ax] = integrate_longitudinal(veh.x, veh.vx, ax, dt);
    veh.y = veh.y + veh.vy * dt + 0.5 * ay * dt^2;
    veh.vy = veh.vy + ay * dt;
    veh.ay = ay;
    veh.psi = compute_heading(veh.vx, veh.vy, veh.psi);
end

function [x_new, vx_new, ax_out] = integrate_longitudinal(x, vx, ax, dt)
%INTEGRATE_LONGITUDINAL Integrate forward motion, clamping cleanly at standstill.
    vx_raw = vx + ax * dt;
    if vx_raw <= 0.0 && vx > 0.0 && ax < 0.0
        dt_stop = -vx / ax;
        x_new = x + 0.5 * vx * dt_stop;
        vx_new = 0.0;
        ax_out = 0.0;
    elseif vx <= 0.0 && ax <= 0.0
        x_new = x;
        vx_new = 0.0;
        ax_out = 0.0;
    else
        x_new = x + vx * dt + 0.5 * ax * dt^2;
        vx_new = vx_raw;
        ax_out = ax;
    end
end

function [y, vy, ay] = eval_min_jerk_lane_change(lc, t)
%EVAL_MIN_JERK_LANE_CHANGE 5th-order polynomial trajectory for smooth lane change.
    T = lc.duration;
    tau = (t - lc.t_start) / T;
    dy = lc.y_end - lc.y_start;

    if tau <= 0.0
        y = lc.y_start;
        vy = 0.0;
        ay = 0.0;
    elseif tau >= 1.0
        y = lc.y_end;
        vy = 0.0;
        ay = 0.0;
    else
        y  = lc.y_start + dy * (10*tau^3 - 15*tau^4 + 6*tau^5);
        vy = (dy / T)   * (30*tau^2 - 60*tau^3 + 30*tau^4);
        ay = (dy / T^2) * (60*tau   - 180*tau^2 + 120*tau^3);
    end
end

function psi = compute_heading(vx, vy, prev_psi)
%COMPUTE_HEADING Heading angle [rad] from velocity vector.
    if vx > 1e-3 || abs(vy) > 1e-6
        psi = atan2(vy, max(vx, 1e-3));
    else
        psi = prev_psi;
    end
end
