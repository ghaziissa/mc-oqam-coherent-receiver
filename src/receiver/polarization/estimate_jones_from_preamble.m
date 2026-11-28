function [equalizer_matrix,diagnostics] = estimate_jones_from_preamble( ...
    receiver_input_xy,receiver_settings,known_preamble,o)
%ESTIMATE_JONES_FROM_PREAMBLE Static unitary Jones estimate from the known preamble
% (thesis Sec. 4.3).
% Profile least squares on a clean window of the known dual-polarization
% preamble: for every (CFO, timing) hypothesis the LS channel is projected to
% the nearest unitary matrix and scored by the normalized residual; a coarse
% grid is refined locally. CFO and timing are nuisance parameters here.
% O holds the search ranges/steps and acceptance thresholds.

%% 1. Known preamble waveform on a clean training window
known_waveform = build_known_dualpol_oqam_preamble(receiver_settings,known_preamble);
L = receiver_settings.samples_per_symbol;
Fs = receiver_settings.symbol_rate*L;
design = design_causal_interpolator();
training_index = training_window(o,receiver_settings,design,L);
S = known_waveform(:,training_index+1);
gram = S*S';
equalizer_matrix = [];
diagnostics = struct('mode',"preamble",'completed',false, ...
    'termination_identifier',"",'termination_message',"", ...
    'equalizer_matrix',[],'profile_cfo_hz',NaN,'profile_timing_T',NaN, ...
    'normalized_residual',NaN);

%% 2. Reject a badly conditioned preamble (the LS channel would be unreliable)
preamble_condition = cond(gram);
if ~isfinite(preamble_condition) || preamble_condition > o.conditioning_threshold
    diagnostics.termination_identifier = "polarization:PreambleBadlyConditioned";
    diagnostics.termination_message = sprintf( ...
        'Preamble Gram condition number %.6g exceeds threshold %.6g.', ...
        preamble_condition,o.conditioning_threshold);
    return
end

%% 3. Coarse, then local fine (timing, CFO) search of the profile residual
streams = {upsample_by_two(receiver_input_xy(1,:),design), ...
    upsample_by_two(receiver_input_xy(2,:),design)};
coarse_cfo = make_grid(o.cfo_search_range_hz,o.coarse_cfo_step_hz);
coarse_timing = make_grid(o.timing_search_range_T,o.coarse_timing_step_T);
coarse_best = profile_grid(streams,S,gram,training_index,coarse_cfo,coarse_timing,Fs,L);
fine_cfo = local_grid(coarse_best.cfo_hz,o.coarse_cfo_step_hz, ...
    o.fine_cfo_step_hz,o.cfo_search_range_hz);
fine_timing = local_grid(coarse_best.timing_T,o.coarse_timing_step_T, ...
    o.fine_timing_step_T,o.timing_search_range_T);
best = profile_grid(streams,S,gram,training_index,fine_cfo,fine_timing,Fs,L);
diagnostics.profile_cfo_hz = best.cfo_hz;
diagnostics.profile_timing_T = best.timing_T;
diagnostics.normalized_residual = best.normalized_residual;

%% 4. Accept only off the search boundary and below the residual threshold
if o.reject_search_boundary ...
        && (is_on_boundary(best.cfo_hz,o.cfo_search_range_hz,o.fine_cfo_step_hz) ...
        || is_on_boundary(best.timing_T,o.timing_search_range_T,o.fine_timing_step_T))
    diagnostics.termination_identifier = "polarization:AcquisitionSearchBoundary";
    diagnostics.termination_message = ...
        'Best profile likelihood point lies on a configured search boundary.';
    return
end
if ~isfinite(best.normalized_residual) ...
        || best.normalized_residual > o.normalized_residual_threshold
    diagnostics.termination_identifier = "polarization:AcquisitionResidualTooLarge";
    diagnostics.termination_message = sprintf( ...
        'Best normalized residual %.6g exceeds threshold %.6g.', ...
        best.normalized_residual,o.normalized_residual_threshold);
    return
end
% Equalizer = Hermitian of the estimated unitary channel.
equalizer_matrix = best.channel_unitary';
diagnostics.equalizer_matrix = equalizer_matrix;
diagnostics.completed = true;
diagnostics.termination_identifier = "polarization:PreambleEstimateComplete";
end

function training_index = training_window(o,receiver_settings,design,L)
% Known-preamble samples whose interpolation support stays inside the preamble.
maximum_timing_samples = ceil(max(abs(o.timing_search_range_T))*L);
rrc_group_delay_samples = receiver_settings.rrc_span_symbols*L/2;
support = design.group_delay_input_samples+maximum_timing_samples;
if ~isempty(o.clean_window_samples_zero_based)
    requested = o.clean_window_samples_zero_based;
    assert(isnumeric(requested) && isreal(requested) && isrow(requested) ...
        && all(isfinite(requested)) && all(mod(requested,1)==0), ...
        'polarization:InvalidCleanTrainingWindow', ...
        'The clean window must contain finite real integer sample indices in a row.');
    if numel(requested)==2
        training_index = requested(1):requested(2);
    else
        training_index = requested;
    end
else
    first = rrc_group_delay_samples+support;
    last = receiver_settings.preamble_symbols*L-1-support;
    training_index = first:last;
end
assert(numel(training_index)>=2 && all(diff(training_index)>0), ...
    'polarization:InvalidCleanTrainingWindow', ...
    'The clean window must contain at least two strictly increasing sample indices.');
assert(training_index(1)-support>=rrc_group_delay_samples ...
    && training_index(end)+support<=receiver_settings.preamble_symbols*L-1, ...
    'polarization:TrainingWindowTouchesUnknownPayload', ...
    'The configured training/interpolation support is outside the clean known-preamble interval.');
end

function best = profile_grid(streams,S,gram,training_index,cfo_grid,timing_grid,Fs,L)
% For each timing hypothesis the training samples are read once; for each CFO:
% LS channel, its nearest unitary matrix and the normalized residual.
cross_reference = S';
phase_time = training_index/Fs;
best = struct('normalized_residual',Inf,'cfo_hz',NaN,'timing_T',NaN,'channel_unitary',[]);
for timing = timing_grid
    R = [farrow_interpolator(streams{1},training_index,timing,L); ...
        farrow_interpolator(streams{2},training_index,timing,L)];
    for cfo = cfo_grid
        corrected = R.*exp(-1j*2*pi*cfo*phase_time);
        channel_ls = (corrected*cross_reference)/gram;
        [left,~,right] = svd(channel_ls);
        channel_unitary = left*right';   % nearest unitary (Procrustes)
        value = norm(corrected-channel_unitary*S,'fro')^2 ...
            /max(norm(corrected,'fro')^2,realmin);
        if value < best.normalized_residual
            best = struct('normalized_residual',value,'cfo_hz',cfo, ...
                'timing_T',timing,'channel_unitary',channel_unitary);
        end
    end
end
end

function grid = make_grid(range,step)
% Uniform grid from range(1) to range(2) that always includes range(2).
if range(1)==range(2)
    grid = range(1);
else
    grid = range(1):step:range(2);
    if grid(end)<range(2)-step*1e-9
        grid(end+1) = range(2);
    end
end
end

function grid = local_grid(center,radius,step,range)
% Fine grid within +-RADIUS of CENTER, clipped to RANGE, always containing CENTER.
first = max(range(1),center-radius);
last = min(range(2),center+radius);
grid = make_grid([first last],step);
if ~any(abs(grid-center)<=max(1,abs(center))*eps*8)
    grid = sort([grid center]);
end
grid = unique(grid);
end

function result = is_on_boundary(value,range,resolution)
% True when VALUE lies within half a grid step of either end of RANGE.
if range(1)==range(2)
    result = false;
else
    tolerance = resolution/2+max(1,max(abs(range)))*eps*8;
    result = abs(value-range(1))<=tolerance || abs(value-range(2))<=tolerance;
end
end
