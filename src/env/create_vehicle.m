function veh = create_vehicle(id, x, y, vx, opts)
%CREATE_VEHICLE Construct a vehicle state struct for Stage 1+ simulation.
%   veh = create_vehicle(id, x, y, vx, Name=Value) creates a standardized
%   vehicle struct with 2D kinematics, physical dimensions, RCS, and an
%   optional maneuver definition.
%
%   Inputs:
%       id          - Numeric vehicle identifier (0 reserved for ego by convention)
%       x           - Longitudinal position [m]
%       y           - Lateral position [m]
%       vx          - Longitudinal velocity [m/s]
%
%   Name-Value Options:
%       vy          - Lateral velocity [m/s] (default: 0.0)
%       ax          - Longitudinal acceleration [m/s^2] (default: 0.0)
%       ay          - Lateral acceleration [m/s^2] (default: 0.0)
%       length      - Vehicle length [m] (default: 4.5)
%       width       - Vehicle width [m] (default: 1.8)
%       rcs_dbsm    - Radar cross-section [dBsm] (default: 10.0)
%       is_ego      - Logical ego flag (default: false)
%       maneuver    - Optional maneuver struct or function handle @(veh, t, dt)

    arguments
        id (1,1) double = 0
        x (1,1) double = 0.0
        y (1,1) double = 0.0
        vx (1,1) double = 0.0
        opts.vy (1,1) double = 0.0
        opts.ax (1,1) double = 0.0
        opts.ay (1,1) double = 0.0
        opts.length (1,1) double {mustBePositive} = 4.5
        opts.width (1,1) double {mustBePositive} = 1.8
        opts.rcs_dbsm (1,1) double = 10.0
        opts.is_ego (1,1) logical = false
        opts.maneuver = []
    end

    if vx > 0 || abs(opts.vy) > 1e-6
        psi = atan2(opts.vy, max(vx, 1e-3));
    else
        psi = 0.0;
    end

    veh = struct( ...
        'id',       id, ...
        'x',        x, ...
        'y',        y, ...
        'vx',       vx, ...
        'vy',       opts.vy, ...
        'ax',       opts.ax, ...
        'ay',       opts.ay, ...
        'psi',      psi, ...
        'length',   opts.length, ...
        'width',    opts.width, ...
        'rcs_dbsm', opts.rcs_dbsm, ...
        'is_ego',   opts.is_ego, ...
        'maneuver', opts.maneuver ...
    );
end
