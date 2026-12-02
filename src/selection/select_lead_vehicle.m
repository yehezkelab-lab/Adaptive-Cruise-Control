function [lead_target, selector_state, sel_info] = select_lead_vehicle(tracks, selector_state, cfg, opts)
%SELECT_LEAD_VEHICLE Select the closest in-path lead vehicle (CIPV) for ACC.
%   [lead_target, selector_state, sel_info] = select_lead_vehicle(tracks) uses
%   default_config() without persistent state.
%   [lead_target, selector_state, sel_info] = select_lead_vehicle(tracks, selector_state, cfg, Name=Value)
%   filters confirmed tracks by ego-lane geometry, rejects adjacent-lane
%   traffic, predicts early cut-ins, and applies lateral & longitudinal
%   hysteresis to prevent target chatter.
%
%   Inputs:
%       tracks          - Struct array of tracks from track_targets_kalman
%       selector_state  - Persistent selector state struct (pass [] on frame 1)
%       cfg             - Config struct from default_config() (optional)
%
%   Name-Value Options:
%       min_range_m             - Minimum valid forward distance [m] (default: 1.0)
%       max_range_m             - Maximum valid forward distance [m] (default: 150.0)
%       lane_enter_half_width   - Ego-lane entry half-width [m] (default: 0.48 * lane_width)
%       lane_exit_half_width    - Ego-lane exit hysteresis half-width [m] (default: 0.60 * lane_width)
%       range_hysteresis_m      - Longitudinal advantage for immediate switch [m] (default: 1.5)
%       switch_hold_frames      - Consecutive frames needed to switch near-tied targets (default: 3)
%       enable_cut_in_pred      - Enable predictive cut-in handover (default: true)
%       cut_in_lookahead_s      - Lateral prediction horizon for cut-in [s] (default: 0.8)
%       cut_in_min_vy           - Min inward lateral speed for cut-in [m/s] (default: 0.40)
%       cut_in_max_y            - Max lateral offset to evaluate cut-in [m] (default: 0.90 * lane_width)
%       cut_in_confirm_frames   - Consecutive frames required for predictive cut-in (default: 2)
%       confirmed_only          - Ignore tracks with status == 'tentative' (default: true)
%
%   Outputs:
%       lead_target     - 1x1 struct for the selected lead vehicle, or [] if none
%       selector_state  - Updated persistent selector state for next frame
%       sel_info        - Diagnostics struct (in_path_ids, rejected_ids, cut_in_ids, reason)

    arguments
        tracks struct = struct([])
        selector_state = []
        cfg struct = struct()
        opts.min_range_m (1,1) double {mustBeNonnegative} = 1.0
        opts.max_range_m (1,1) double {mustBePositive} = 150.0
        opts.lane_enter_half_width double = []
        opts.lane_exit_half_width double = []
        opts.range_hysteresis_m (1,1) double {mustBeNonnegative} = 1.5
        opts.switch_hold_frames (1,1) double {mustBeInteger, mustBePositive} = 3
        opts.enable_cut_in_pred (1,1) logical = true
        opts.cut_in_lookahead_s (1,1) double {mustBeNonnegative} = 0.8
        opts.cut_in_min_vy (1,1) double {mustBeNonnegative} = 0.40
        opts.cut_in_max_y double = []
        opts.cut_in_confirm_frames (1,1) double {mustBeInteger, mustBePositive} = 2
        opts.confirmed_only (1,1) logical = true
    end

    if isempty(fieldnames(cfg))
        cfg = default_config();
    end

    lane_w = cfg.road.lane_width;
    if isempty(opts.lane_enter_half_width)
        enter_hw = 0.48 * lane_w;
    else
        enter_hw = opts.lane_enter_half_width;
    end
    if isempty(opts.lane_exit_half_width)
        exit_hw = 0.60 * lane_w;
    else
        exit_hw = opts.lane_exit_half_width;
    end
    if exit_hw < enter_hw
        error('select_lead_vehicle:InvalidHysteresis', ...
            'lane_exit_half_width (%.3f) must be >= lane_enter_half_width (%.3f).', ...
            exit_hw, enter_hw);
    end
    if isempty(opts.cut_in_max_y)
        cut_in_max_y = 0.90 * lane_w;
    else
        cut_in_max_y = opts.cut_in_max_y;
    end

    if isempty(selector_state) || ~isstruct(selector_state) || ~isfield(selector_state, 'current_lead_id')
        selector_state = init_selector_state();
    end
    selector_state.frame_count = selector_state.frame_count + 1;

    n_trk = numel(tracks);
    in_path_idx = [];
    rejected_ids = [];
    cut_in_ids = [];
    cand_reasons = cell(1, n_trk);
    cand_y_pred = nan(1, n_trk);

    new_cutin_counts = struct('id', {}, 'count', {});

    for i = 1:n_trk
        trk = tracks(i);
        tid = get_track_id(trk, i);

        if opts.confirmed_only && isfield(trk, 'status') && strcmp(trk.status, 'tentative')
            rejected_ids(end + 1) = tid; %#ok<AGROW>
            continue;
        end

        xm = trk.x_m;
        ym = trk.y_m;
        vym = get_field_default(trk, 'vy_mps', 0.0);
        if isnan(vym)
            vym = 0.0;
        end

        if xm < opts.min_range_m || xm > opts.max_range_m
            rejected_ids(end + 1) = tid; %#ok<AGROW>
            continue;
        end

        y_pred = ym + vym * opts.cut_in_lookahead_s;
        cand_y_pred(i) = y_pred;

        is_prev_lead = ~isempty(selector_state.current_lead_id) && (tid == selector_state.current_lead_id);
        is_moving_inward = (ym * vym < 0.0) && (abs(vym) >= opts.cut_in_min_vy);
        is_moving_outward = (ym * vym > 0.0) && (abs(vym) >= opts.cut_in_min_vy);

        % Evaluate predictive cut-in persistence
        is_cut_in_raw = opts.enable_cut_in_pred && ...
            (abs(ym) > enter_hw) && (abs(ym) <= cut_in_max_y) && ...
            is_moving_inward && (abs(y_pred) <= enter_hw);

        prev_cnt = lookup_counter(selector_state.cutin_counts, tid);
        if is_cut_in_raw
            cur_cnt = prev_cnt + 1;
            new_cutin_counts(end + 1) = struct('id', tid, 'count', cur_cnt); %#ok<AGROW>
        else
            cur_cnt = 0;
        end
        is_cut_in_confirmed = is_cut_in_raw && (cur_cnt >= opts.cut_in_confirm_frames);

        % Lane eligibility with lateral hysteresis & cut-out release
        if abs(ym) <= enter_hw
            in_path_idx(end + 1) = i; %#ok<AGROW>
            cand_reasons{i} = 'in_lane';
        elseif is_prev_lead && (abs(ym) <= exit_hw) && ~is_moving_outward
            in_path_idx(end + 1) = i; %#ok<AGROW>
            cand_reasons{i} = 'hysteresis_hold';
        elseif is_cut_in_confirmed
            in_path_idx(end + 1) = i; %#ok<AGROW>
            cand_reasons{i} = 'cut_in_predicted';
            cut_in_ids(end + 1) = tid; %#ok<AGROW>
        else
            rejected_ids(end + 1) = tid; %#ok<AGROW>
        end
    end

    selector_state.cutin_counts = new_cutin_counts;

    if isempty(in_path_idx)
        lead_target = [];
        selector_state.current_lead_id = [];
        selector_state.challenger_id = [];
        selector_state.challenger_count = 0;
        sel_info = struct( ...
            'has_lead',     false, ...
            'lead_id',      [], ...
            'in_path_ids',  [], ...
            'rejected_ids', rejected_ids, ...
            'cut_in_ids',   cut_in_ids, ...
            'reason',       'no_lead' ...
        );
        return;
    end

    % Closest in-path candidate (CIPV)
    [~, order] = sort([tracks(in_path_idx).x_m], 'ascend');
    in_path_idx = in_path_idx(order);
    in_path_ids = arrayfun(@(idx) get_track_id(tracks(idx), idx), in_path_idx);

    best_idx = in_path_idx(1);
    best_id = get_track_id(tracks(best_idx), best_idx);
    selected_idx = best_idx;

    % Longitudinal handover hysteresis when current lead is still in-path
    if ~isempty(selector_state.current_lead_id) && (best_id ~= selector_state.current_lead_id)
        cur_pos = find(in_path_ids == selector_state.current_lead_id, 1);
        if ~isempty(cur_pos)
            cur_idx = in_path_idx(cur_pos);
            dx_adv = tracks(cur_idx).x_m - tracks(best_idx).x_m;

            if dx_adv >= opts.range_hysteresis_m
                % Clear closer target (e.g., cut-in ahead of old lead): immediate handover
                selector_state.challenger_id = [];
                selector_state.challenger_count = 0;
            else
                % Near-tie: hold current lead unless challenger persists
                if ~isempty(selector_state.challenger_id) && (selector_state.challenger_id == best_id)
                    selector_state.challenger_count = selector_state.challenger_count + 1;
                else
                    selector_state.challenger_id = best_id;
                    selector_state.challenger_count = 1;
                end

                if selector_state.challenger_count < opts.switch_hold_frames
                    selected_idx = cur_idx;
                else
                    selector_state.challenger_id = [];
                    selector_state.challenger_count = 0;
                end
            end
        else
            selector_state.challenger_id = [];
            selector_state.challenger_count = 0;
        end
    else
        selector_state.challenger_id = [];
        selector_state.challenger_count = 0;
    end

    sel_trk = tracks(selected_idx);
    sel_id = get_track_id(sel_trk, selected_idx);
    sel_reason = cand_reasons{selected_idx};
    if ~isempty(selector_state.current_lead_id) && (sel_id ~= selector_state.current_lead_id) && ...
            strcmp(sel_reason, 'in_lane')
        sel_reason = 'closest_handover';
    end

    selector_state.current_lead_id = sel_id;

    lead_target = build_lead_struct( ...
        sel_trk, sel_id, strcmp(cand_reasons{selected_idx}, 'cut_in_predicted'), ...
        cand_y_pred(selected_idx), sel_reason);

    sel_info = struct( ...
        'has_lead',     true, ...
        'lead_id',      sel_id, ...
        'in_path_ids',  in_path_ids, ...
        'rejected_ids', rejected_ids, ...
        'cut_in_ids',   cut_in_ids, ...
        'reason',       sel_reason ...
    );
end

function state = init_selector_state()
%INIT_SELECTOR_STATE Create an empty persistent target-selector state struct.
    state = struct( ...
        'current_lead_id',  [], ...
        'challenger_id',    [], ...
        'challenger_count', 0, ...
        'cutin_counts',     struct('id', {}, 'count', {}), ...
        'frame_count',      0 ...
    );
end

function cnt = lookup_counter(arr, tid)
%LOOKUP_COUNTER Retrieve frame counter for track ID tid.
    cnt = 0;
    for k = 1:numel(arr)
        if arr(k).id == tid
            cnt = arr(k).count;
            return;
        end
    end
end

function tid = get_track_id(trk, fallback_idx)
%GET_TRACK_ID Extract numeric track ID with index fallback.
    if isfield(trk, 'id') && ~isempty(trk.id)
        tid = trk.id;
    else
        tid = fallback_idx;
    end
end

function val = get_field_default(s, field_name, default_val)
%GET_FIELD_DEFAULT Safely retrieve optional scalar field.
    if isfield(s, field_name) && ~isempty(s.(field_name))
        val = s.(field_name);
    else
        val = default_val;
    end
end

function lead = build_lead_struct(trk, tid, is_cut_in, y_pred_m, reason)
%BUILD_LEAD_STRUCT Format selected lead target struct for Stage 7 ACC.
    xm = trk.x_m;
    ym = trk.y_m;
    vxm = get_field_default(trk, 'vx_mps', 0.0);
    vym = get_field_default(trk, 'vy_mps', 0.0);

    if vxm < -1e-3
        ttc_s = -xm / vxm;
    else
        ttc_s = inf;
    end

    lead = struct( ...
        'id',               tid, ...
        'x_m',              xm, ...
        'vx_mps',           vxm, ...
        'y_m',              ym, ...
        'vy_mps',           vym, ...
        'range_m',          get_field_default(trk, 'range_m', hypot(xm, ym)), ...
        'theta_rad',        get_field_default(trk, 'theta_rad', atan2(ym, xm)), ...
        'theta_deg',        get_field_default(trk, 'theta_deg', rad2deg(atan2(ym, xm))), ...
        'vr_mps',           get_field_default(trk, 'vr_mps', vxm), ...
        'snr_db',           get_field_default(trk, 'snr_db', NaN), ...
        'is_coasted',       get_field_default(trk, 'is_coasted', false), ...
        'is_cut_in',        logical(is_cut_in), ...
        'y_pred_m',         y_pred_m, ...
        'ttc_s',            ttc_s, ...
        'selection_reason', reason ...
    );
end
