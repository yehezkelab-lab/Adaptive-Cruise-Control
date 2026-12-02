function [env, cfg] = scenario_double_cut_in_hard_brake(cfg)
%SCENARIO_DOUBLE_CUT_IN_HARD_BRAKE Initialize a 45 s multi-phase cut-in & overtake scenario.
%   [env, cfg] = scenario_double_cut_in_hard_brake() loads default_config()
%   with T_end = 45.0 s and builds a 3-lane highway scenario exercising:
%     Phase 1 (0..4.5 s):   Ego cruises at v_set (90 km/h); Car 2 drifts
%                           near the right-lane edge without entering Ego's lane.
%     Phase 2 (4.5..16.5 s): Car 1 executes a slow left-to-center cut-in
%                           (6.0 s), slows to 64.8 km/h, and sways gently
%                           inside Ego's lane while Ego follows and brakes.
%     Phase 3 (16.5..21.0 s): Car 1 clears to the right lane at a moderate
%                           speed (~77.4 km/h), acting as a slower obstacle
%                           ahead of Car 2 in the right lane; Ego accelerates.
%     Phase 4 (21.0..32.5 s): Car 2 (behind Car 1 in the right lane) accelerates
%                           to ~111.6 km/h to overtake Car 1, cutting into Ego's
%                           center lane INSIDE Ego's d_desired zone (gap < d_des),
%                           passing Car 1, and only afterwards settling back to
%                           ~81 km/h and returning to the right lane ahead of Car 1.
%     Phase 5 (33.5..45.0 s): Target 3 (small-RCS motorcycle) cuts in from the
%                           left lane and slows, testing small-target perception.

    if nargin < 1 || isempty(cfg)
        cfg = default_config();
        cfg.sim.T_end = 45.0;
    end

    lane_centers = ((1:cfg.road.num_lanes) - (cfg.road.num_lanes + 1) / 2) * cfg.road.lane_width;

    road = struct( ...
        'num_lanes',    cfg.road.num_lanes, ...
        'lane_width',   cfg.road.lane_width, ...
        'lane_centers', lane_centers ...
    );

    % Ego vehicle in center lane (y = 0 m, v = 25 m/s = 90 km/h)
    ego = create_vehicle(0, 0.0, lane_centers(2), cfg.ego.v_set, ...
        is_ego=true, rcs_dbsm=12.0);

    % Target 1 (Car 1): Standard sedan in left lane (+3.5 m)
    t1_maneuver = @(veh, t_now, dt) step_target1_maneuver(veh, t_now, dt, lane_centers);
    target_1 = create_vehicle(1, 88.0, lane_centers(3), 24.0, ...
        rcs_dbsm=11.0, length=4.5, width=1.8, maneuver=t1_maneuver);

    % Target 2 (Car 2): Larger sedan/SUV in right lane (-3.5 m) behind Car 1
    t2_maneuver = @(veh, t_now, dt) step_target2_maneuver(veh, t_now, dt, lane_centers);
    target_2 = create_vehicle(2, 51.0, lane_centers(1), 21.0, ...
        rcs_dbsm=13.5, length=4.8, width=1.9, maneuver=t2_maneuver);

    % Target 3: Motorcycle (compact dimensions, low RCS) in left lane (+3.5 m)
    t3_maneuver = @(veh, t_now, dt) step_target3_motorcycle_maneuver(veh, t_now, dt, lane_centers);
    target_3 = create_vehicle(3, 145.0, lane_centers(3), 21.5, ...
        rcs_dbsm=-3.0, length=2.1, width=0.85, maneuver=t3_maneuver);

    env = struct( ...
        't',       0.0, ...
        'dt',      cfg.sim.dt, ...
        'road',    road, ...
        'ego',     ego, ...
        'targets', [target_1, target_2, target_3] ...
    );
end

function veh = step_target1_maneuver(veh, t_now, dt, lane_centers)
%STEP_TARGET1_MANEUVER Slow cut-in, in-lane sway, brake, then exit right at moderate speed.
    t_next = t_now + dt;

    if t_now >= 9.0 && t_now < 13.0
        ax_eff = -1.50; % Slow 24 -> 18 m/s (86.4 -> 64.8 km/h)
    elseif t_now >= 16.5 && t_now < 19.5
        ax_eff = 1.15;  % Ease to moderate 21.45 m/s (77.2 km/h) as obstacle for Car 2
    elseif t_now >= 22.5 && t_now < 25.0
        ax_eff = -0.60; % Hold moderate ~20.0 m/s (72.0 km/h) in right lane
    else
        ax_eff = 0.0;
    end

    if t_next <= 4.5
        [y_new, vy_new, ay_new] = windowed_sine_sway(lane_centers(3), -0.25, 0.0, 4.5, 1, t_next);
    elseif t_next < 10.5
        % Slow 6.0 s cut-in from left lane (+3.5) to center lane (0.0)
        [y_new, vy_new, ay_new] = min_jerk_poly(lane_centers(3), lane_centers(2), 4.5, 6.0, t_next);
    elseif t_next <= 16.5
        % Lateral sway inside Ego's lane (+/- 0.60 m, well inside +/-1.68 m gate)
        [y_new, vy_new, ay_new] = windowed_sine_sway(lane_centers(2), 0.60, 10.5, 6.0, 2, t_next);
    elseif t_next < 20.0
        % Clean lane change to right lane (-3.5 m)
        [y_new, vy_new, ay_new] = min_jerk_poly(lane_centers(2), lane_centers(1), 16.5, 3.5, t_next);
    else
        y_new = lane_centers(1); vy_new = 0.0; ay_new = 0.0;
    end

    [veh.x, veh.vx, veh.ax] = integrate_lon_safe(veh.x, veh.vx, ax_eff, dt);
    veh.y = y_new;
    veh.vy = vy_new;
    veh.ay = ay_new;
    veh.psi = atan2(veh.vy, max(veh.vx, 1e-3));
end

function veh = step_target2_maneuver(veh, t_now, dt, lane_centers)
%STEP_TARGET2_MANEUVER Lane-edge drift, high-speed overtake cut-in inside d_des, then settle.
    t_next = t_now + dt;

    if t_now >= 15.8 && t_now < 20.5
        ax_eff = 2.10;  % Accelerate 21 -> 30.87 m/s (75.6 -> 111.1 km/h) to overtake Car 1
    elseif t_now >= 26.5 && t_now < 30.5
        ax_eff = -2.05; % Settle back 30.87 -> 22.67 m/s (111.1 -> 81.6 km/h) after passing Car 1
    else
        ax_eff = 0.0;
    end

    if t_next <= 12.0
        % Subtle drift toward Ego's lane boundary (-3.5 up to -2.15 m) without crossing +/-1.68 m
        [y_new, vy_new, ay_new] = smooth_encroachment(lane_centers(1), 1.35, 0.0, 12.0, t_next);
    elseif t_next <= 20.6
        y_new = lane_centers(1); vy_new = 0.0; ay_new = 0.0;
    elseif t_next < 23.0
        % High-speed overtake cut-in into Ego's center lane inside d_desired
        [y_new, vy_new, ay_new] = min_jerk_poly(lane_centers(1), lane_centers(2), 20.6, 2.4, t_next);
    elseif t_next <= 27.5
        % Hold center lane while passing Car 1 at high speed
        y_new = lane_centers(2); vy_new = 0.0; ay_new = 0.0;
    elseif t_next < 31.0
        % Complete overtake cleanly back to right lane ahead of Car 1
        [y_new, vy_new, ay_new] = min_jerk_poly(lane_centers(2), lane_centers(1), 27.5, 3.5, t_next);
    else
        y_new = lane_centers(1); vy_new = 0.0; ay_new = 0.0;
    end

    [veh.x, veh.vx, veh.ax] = integrate_lon_safe(veh.x, veh.vx, ax_eff, dt);
    veh.y = y_new;
    veh.vy = vy_new;
    veh.ay = ay_new;
    veh.psi = atan2(veh.vy, max(veh.vx, 1e-3));
end

function veh = step_target3_motorcycle_maneuver(veh, t_now, dt, lane_centers)
%STEP_TARGET3_MOTORCYCLE_MANEUVER Small-RCS motorcycle cruising left, then cutting in late.
    t_next = t_now + dt;

    if t_now >= 36.0 && t_now < 39.5
        ax_eff = -1.00; % Slow 21.5 -> 18.0 m/s (77.4 -> 64.8 km/h) after entering Ego's lane
    else
        ax_eff = 0.0;
    end

    if t_next <= 33.5
        [y_new, vy_new, ay_new] = windowed_sine_sway(lane_centers(3), -0.35, 10.0, 20.0, 2, t_next);
    elseif t_next < 37.0
        % Cut in from left lane (+3.5 -> 0.0 m)
        [y_new, vy_new, ay_new] = min_jerk_poly(lane_centers(3), lane_centers(2), 33.5, 3.5, t_next);
    else
        y_new = lane_centers(2); vy_new = 0.0; ay_new = 0.0;
    end

    [veh.x, veh.vx, veh.ax] = integrate_lon_safe(veh.x, veh.vx, ax_eff, dt);
    veh.y = y_new;
    veh.vy = vy_new;
    veh.ay = ay_new;
    veh.psi = atan2(veh.vy, max(veh.vx, 1e-3));
end

function [y, vy, ay] = windowed_sine_sway(y_center, amp, t_start, duration, num_cycles, t)
%WINDOWED_SINE_SWAY Smooth Hann-windowed lateral oscillation with C1 endpoints.
    if t <= t_start || t >= t_start + duration
        y = y_center; vy = 0.0; ay = 0.0;
        return;
    end
    u = (t - t_start) / duration;
    w = 0.5 * (1.0 - cos(2.0 * pi * u));
    dw = (pi / duration) * sin(2.0 * pi * u);
    ddw = (2.0 * pi^2 / duration^2) * cos(2.0 * pi * u);

    omega = 2.0 * pi * num_cycles / duration;
    s = sin(omega * (t - t_start));
    ds = omega * cos(omega * (t - t_start));
    dds = -omega^2 * s;

    y = y_center + amp * w * s;
    vy = amp * (dw * s + w * ds);
    ay = amp * (ddw * s + 2.0 * dw * ds + w * dds);
end

function [y, vy, ay] = smooth_encroachment(y_base, peak_shift, t_start, duration, t)
%SMOOTH_ENCROACHMENT Raised-cosine drift toward lane edge without full lane entry.
    if t <= t_start || t >= t_start + duration
        y = y_base; vy = 0.0; ay = 0.0;
        return;
    end
    phi = 2.0 * pi * (t - t_start) / duration;
    dphi = 2.0 * pi / duration;
    y = y_base + peak_shift * 0.5 * (1.0 - cos(phi));
    vy = peak_shift * 0.5 * dphi * sin(phi);
    ay = peak_shift * 0.5 * dphi^2 * cos(phi);
end

function [y, vy, ay] = min_jerk_poly(y_start, y_end, t_start, duration, t)
%MIN_JERK_POLY 5th-order minimum-jerk polynomial lane-change profile.
    tau = (t - t_start) / duration;
    dy = y_end - y_start;
    if tau <= 0.0
        y = y_start; vy = 0.0; ay = 0.0;
    elseif tau >= 1.0
        y = y_end; vy = 0.0; ay = 0.0;
    else
        y  = y_start + dy * (10*tau^3 - 15*tau^4 + 6*tau^5);
        vy = (dy / duration)   * (30*tau^2 - 60*tau^3 + 30*tau^4);
        ay = (dy / duration^2) * (60*tau   - 180*tau^2 + 120*tau^3);
    end
end

function [x_new, vx_new, ax_out] = integrate_lon_safe(x, vx, ax, dt)
%INTEGRATE_LON_SAFE Integrate longitudinal motion with standstill clamp.
    vx_raw = vx + ax * dt;
    if vx_raw <= 0.0 && vx > 0.0 && ax < 0.0
        dt_stop = -vx / ax;
        x_new = x + 0.5 * vx * dt_stop;
        vx_new = 0.0;
        ax_out = 0.0;
    elseif vx <= 0.0 && ax <= 0.0
        x_new = x; vx_new = 0.0; ax_out = 0.0;
    else
        x_new = x + vx * dt + 0.5 * ax * dt^2;
        vx_new = vx_raw;
        ax_out = ax;
    end
end
