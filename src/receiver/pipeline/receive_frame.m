function [receiver,fallbacks] = receive_frame(y,receiver_settings,known_preamble,correction_settings)
%RECEIVE_FRAME The receiver, after polarization demultiplexing.
% Y is the polarization-compensated frame after CD compensation (2x32898 for
% the default frame). RECEIVER_SETTINGS holds the rates, frame geometry and
% known CD; KNOWN_PREAMBLE the known edge-preamble symbols;
% CORRECTION_SETTINGS.enable_cfo_cd_delay switches the CFO-induced CD delay
% correction.
%  1. First pass: coarse CFO, CFO-induced CD delay correction, preamble
%     acquisition, detector-gain calibration (with window retry), Gardner PI
%     timing loop and carrier-phase recovery.
%  2. Full-turn refit (inside the first pass): if the unwrapped and the
%     complex-profile carrier fits of the preamble differ by a full turn
%     (2*pi), the acquisition is redone with the complex fit.
%  3. Joint X/Y re-acquisition: if step 2 fired, timing failed, or the common
%     acquisition timing lies outside (-0.5, 0.5) T, timing and CFO are
%     re-estimated jointly from both polarizations (two passes).
%  4. Second timing pass: if the 16- and 128-symbol phase references of the
%     timing detector differ by more than 45 degrees in any tracked block (or
%     timing stopped), the gain calibration and the timing loop are rerun
%     with 128-symbol phase contexts.
%  5. Full-frame integer-pi correction of the M-BPS output.
% FALLBACKS reports which of steps 2-4 fired. Steps 4 and 5 use future
% samples, so this is an offline receiver that processes whole frames.
cfg = receiver_settings;
cfg.sample_rate = cfg.symbol_rate*cfg.samples_per_symbol;
enable_delay = logical(correction_settings.enable_cfo_cd_delay);
fallbacks = struct('full_turn_refit',false,'joint_reacquisition',false, ...
    'second_timing_pass',false);

%% Steps 1-2: first pass, including the full-turn refit
[receiver,fallbacks.full_turn_refit] = first_receiver_pass(y,cfg,known_preamble,enable_delay);
if isempty(receiver.acquisition_xy), return; end

%% Step 3: joint X/Y re-acquisition when the acquisition is doubtful
if fallbacks.full_turn_refit || timing_abort(receiver) ...
        || abs(receiver.initial_common_timing_T)>=.5
    fallbacks.joint_reacquisition = true;
    receiver = joint_xy_reacquisition(y,cfg,known_preamble,enable_delay,receiver);
end

%% Step 4: second timing pass (phase-reference check, or a timing failure)
if receiver.completed
    fallbacks.second_timing_pass = needs_second_timing_pass(receiver,cfg);
else
    fallbacks.second_timing_pass = timing_abort(receiver);
end
% The second pass reruns the gain calibration and the timing loop with
% 128-symbol phase contexts from the existing acquisition; acquisition itself
% is not repeated.
if fallbacks.second_timing_pass
    long_phase_context = true;
    receiver = receive_after_acquisition(receiver.corrected_receiver_input_xy,cfg, ...
        known_preamble,receiver.acquisition_xy,receiver.coarse_cfo_hz, ...
        receiver.cfo_cd_delay_correction,long_phase_context);
end

%% Step 5: full-frame integer-pi correction of the M-BPS output
if receiver.completed
    for polarization = ["x","y"]
        cprs = receiver.(polarization).cprs;
        receiver.(polarization).cprs.mbps = mbps_full_frame_pi_correction(cprs.mbps, ...
            cprs.cpr_input_rails,known_preamble.(polarization), ...
            receiver.(polarization).rails.symbol_indices,cfg.preamble_symbols, ...
            cprs.causal_pretracker,128);
    end
end
end

function aborted = timing_abort(receiver)
% True when the receiver stopped in the detector-gain calibration, the timing
% loop or the acquisition hold before tracking.
timing_failures = ["timing:InvalidGainUncertainty","timing:NoReliablePolarization", ...
    "timing:StepGuard","timing:HoldDriftTooLarge"];
aborted = ~receiver.completed && any(receiver.termination_identifier==timing_failures);
end
