function receiver = receive_after_acquisition(corrected_input,cfg,known_preamble, ...
    acquisition,coarse_cfo_hz,delay,long_phase_context)
%RECEIVE_AFTER_ACQUISITION Gain calibration, timing loop and carrier recovery.
% Runs after the preamble acquisition of both polarizations (ACQUISITION).
% LONG_PHASE_CONTEXT=false: the timing detector takes its phase reference from
% each 16-symbol block (first pass); true: from the 128-symbol context around
% it (second timing pass). Failures are returned in termination_identifier
% and termination_message, not thrown.

%% 1. Common acquisition timing (X/Y mean after wrapping their difference)
tau_xy = [acquisition{1}.timing_acquisition.tau_hat_symbols, ...
    acquisition{2}.timing_acquisition.tau_hat_symbols];
delta = mod(tau_xy(2)-tau_xy(1)+.5,1)-.5;
receiver = struct('completed',false,'termination_identifier',"",'termination_message',"", ...
    'coarse_cfo_hz',coarse_cfo_hz,'cfo_cd_delay_correction',delay, ...
    'corrected_receiver_input_xy',corrected_input,'acquisition_xy',{acquisition}, ...
    'initial_common_timing_T',mean([tau_xy(1),tau_xy(1)+delta]));

%% 2. Interpolate, calibrate the detector gain, track timing, then recover
%  the carrier phase of each polarization
try
    design = design_causal_interpolator();
    streams = {upsample_by_two(acquisition{1}.rx_carrier_corrected,design), ...
        upsample_by_two(acquisition{2}.rx_carrier_corrected,design)};
    [calibration,handover_symbol] = calibrate_detector_gain(streams,cfg,tau_xy, ...
        acquisition,long_phase_context);
    timing = track_timing(streams,cfg,calibration,handover_symbol,long_phase_context);
    names = ["x","y"];
    branches = cell(1,2);
    for b = 1:2
        rails = struct('YI',timing.YI{b},'YQ',timing.YQ{b}, ...
            'symbol_indices',timing.symbol_indices, ...
            'physical_times_I',timing.physical_times_I, ...
            'physical_times_Q',timing.physical_times_Q);
        branches{b} = struct('acquisition',acquisition{b},'rails',rails, ...
            'cprs',carrier_phase_recovery(rails,known_preamble.(names(b)),cfg));
    end
    receiver.calibration = calibration;
    receiver.handover_symbol = handover_symbol;
    receiver.timing = timing;
    receiver.x = branches{1};
    receiver.y = branches{2};
    receiver.completed = true;
catch exception
    receiver.termination_identifier = string(exception.identifier);
    receiver.termination_message = string(exception.message);
end
end
