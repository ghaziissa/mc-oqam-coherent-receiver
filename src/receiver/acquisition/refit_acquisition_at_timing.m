function refit = refit_acquisition_at_timing(acquisition,rx,cfg,known_preamble,tau,rough_cfo)
%REFIT_ACQUISITION_AT_TIMING Re-extract the preamble phasors at a given timing and refit.
% Used by the joint X/Y re-acquisition: the preamble phasors are re-extracted
% at timing TAU after removing ROUGH_CFO; the reference time is
% mean(8..119) + 16 = 79.5 symbols.
Rs = cfg.symbol_rate;
L = cfg.samples_per_symbol;
n = 0:numel(rx)-1;
stream = upsample_by_two(rx.*exp(-1j*2*pi*rough_cfo*n/(Rs*L)),design_causal_interpolator());
symbols = 4:cfg.preamble_symbols-5;
p = carrier_phasors(extract_rails(stream,cfg,tau,symbols),known_preamble,symbols);
t = zeros(size(p));
t(1:2:end) = symbols+16+tau;
t(2:2:end) = symbols+16+tau+.5;
refit = acquisition;
refit.rough_cfo_hz = rough_cfo;
refit.timing_acquisition.tau_hat_symbols = tau;
refit.timing_acquisition.reference_time_symbols = 79.5+tau;
refit.carrier_refinement.known_phasor = p;
refit.carrier_refinement.time_symbols = t;
refit.carrier_refinement.observed_phase_rad = unwrap(angle(p));
refit = refit_acquisition_carrier(refit,rx,cfg);
end
