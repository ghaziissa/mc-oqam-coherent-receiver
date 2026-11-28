function needed = needs_second_timing_pass(receiver,cfg)
%NEEDS_SECOND_TIMING_PASS Compare the 16-symbol and 128-symbol detector phases.
% For every tracked block of an eligible polarization, the timing-detector
% phase is searched again on the 128-symbol context, at the same timing. Both
% phases lie on the 32-point grid (2j+1)*pi/64. A difference of more than
% 8 grid steps (45 degrees, closer to quadrature than to agreement, modulo pi)
% in any block calls for the second timing pass (thesis Eq. A.10).

%% 1. Search the detector phase again on the 128-symbol context, same timing
timing = receiver.timing;
design = design_causal_interpolator();
long_phase = NaN(size(timing.phase_rad_xy));
for polarization = find(receiver.calibration.eligible)
    stream = upsample_by_two(receiver.acquisition_xy{polarization}.rx_carrier_corrected,design);
    for block = find(timing.post_handover_block_mask)
        symbols = phase_context_symbols(cfg,timing.block_start_symbols(block)+(0:15));
        long_phase(polarization,block) = detector_phase_search( ...
            extract_rails(stream,cfg,timing.tau_used(block),symbols));
    end
end

%% 2. Compare grid indices modulo pi (32 steps = pi); more than 8 steps = 45 degrees
valid = isfinite(timing.phase_rad_xy) & isfinite(long_phase);
spacing = pi/32;
origin = pi/64;
short_index = mod(round((timing.phase_rad_xy(valid)-origin)/spacing),32);
long_index = mod(round((long_phase(valid)-origin)/spacing),32);
needed = any(abs(mod(short_index-long_index+16,32)-16)>8);
end
