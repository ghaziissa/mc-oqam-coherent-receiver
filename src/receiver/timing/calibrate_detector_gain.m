function [calibration,handover_symbol] = calibrate_detector_gain(streams,cfg,tau_acq_xy, ...
    acquisitions,long_phase_context)
%CALIBRATE_DETECTOR_GAIN Blind detector-gain calibration with window retry.
% Eight probes at +-0.005..0.02 T around the common acquisition timing, on
% symbols 64:255 (thesis Eq. 3.19 and Appendix A.4). If the gain fails its
% acceptance test, later disjoint 192-symbol windows are tried until one
% passes, the interpolator runs out of samples, or the drift budget of the
% acquisition hold is exceeded; the first failure is then reported.
% LONG_PHASE_CONTEXT selects the probe of the first pass (one phase search over
% the whole window) or of the second timing pass (mean over the window's
% 16-symbol blocks, each with a 128-symbol phase context).

%% 1. First calibration window: symbols 64..255
symbols = 64:255;
[calibration,failure] = calibrate_window(streams,cfg,tau_acq_xy,symbols,long_phase_context);
first_failure = failure;

%% 2. Retry loop: check the hold budget, return on success, or move to the
%  next disjoint 192-symbol window
while true
    try
        handover_symbol = tracking_start_symbol(cfg,acquisitions, ...
            calibration.latest_raw_sample_used_zero_based);
    catch budget
        % The second timing pass, and a first window that passed, report the
        % budget failure itself.
        if symbols(1)==64 && (long_phase_context || isempty(failure)), rethrow(budget); end
        error(char(first_failure.identifier),'%s',first_failure.message);
    end
    if isempty(failure), return; end
    symbols = symbols(end)+1+(0:191);
    try
        [calibration,failure] = calibrate_window(streams,cfg,tau_acq_xy,symbols,long_phase_context);
    catch
        error(char(first_failure.identifier),'%s',first_failure.message);
    end
end
end

function [calibration,failure] = calibrate_window(streams,cfg,tau_acq_xy,symbols,long_phase_context)
% Common acquisition timing: X/Y mean after wrapping their difference to
% [-1/2, 1/2) (thesis Eq. A.8).
delta = mod(tau_acq_xy(2)-tau_acq_xy(1)+.5,1)-.5;
tau_common = mean([tau_acq_xy(1),tau_acq_xy(1)+delta]);
offsets = [-.02 -.015 -.01 -.005 .005 .01 .015 .02];
responses = zeros(2,numel(offsets));
latest = zeros(size(responses));
% Detector response of each polarization at the eight probe offsets.
for branch = 1:2
    for probe = 1:numel(offsets)
        [responses(branch,probe),latest(branch,probe)] = probe_ted( ...
            streams{branch},cfg,tau_common+offsets(probe),symbols,long_phase_context);
    end
end
% Gain and acceptance test of each polarization, then the joint gain on the
% averaged response of the accepted (eligible) polarizations.
individual = [detector_gain_from_probes(offsets,responses(1,:)) ...
    detector_gain_from_probes(offsets,responses(2,:))];
eligible = [individual.eligible];
calibration = struct('logical_symbols',symbols,'tau_common',tau_common, ...
    'individual_Kd',[individual.Kd],'eligible',eligible,'joint_Kd',NaN, ...
    'latest_raw_sample_used_zero_based',max(latest,[],'all'));
failure = [];
if ~any(eligible)
    failure = struct('identifier',"timing:NoReliablePolarization", ...
        'message',"Neither polarization passed the detector-gain acceptance test.");
    return
end
joint = detector_gain_from_probes(offsets,mean(responses(eligible,:),1));
calibration.joint_Kd = joint.Kd;
if ~joint.eligible
    failure = struct('identifier',"timing:InvalidGainUncertainty", ...
        'message',"The joint detector gain failed its acceptance test.");
end
end

function [ted,latest] = probe_ted(stream,cfg,tau,symbols,long_phase_context)
% First pass: one phase search over the whole window. Second timing pass: mean
% detector output over the window's 16-symbol blocks, each with its own
% 128-symbol phase context.
if ~long_phase_context
    obs = timing_observation(stream,cfg,tau,symbols,true,false);
    ted = obs.ted;
    latest = obs.latest_raw_sample;
    return
end
blocks = numel(symbols)/16;
teds = zeros(1,blocks);
latests = teds;
for b = 1:blocks
    obs = timing_observation(stream,cfg,tau,symbols((b-1)*16+(1:16)),true,true);
    teds(b) = obs.ted;
    latests(b) = obs.latest_raw_sample;
end
ted = mean(teds);
latest = max(latests);
end
