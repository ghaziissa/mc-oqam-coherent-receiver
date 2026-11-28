function [refit,full_turn_disagreement] = refit_acquisition_carrier(acquisition,rx,cfg)
%REFIT_ACQUISITION_CARRIER Complex-profile carrier refit of an existing acquisition.
% FULL_TURN_DISAGREEMENT is true when the unwrapped preamble phase and the
% complex fit differ by a full turn (2*pi) somewhere along the preamble.
refinement = acquisition.carrier_refinement;
p = refinement.known_phasor;
t = refinement.time_symbols;
Rs = cfg.symbol_rate;
[f,origin] = complex_frequency_fit(p,t,Rs,acquisition.rough_cfo_hz);
fitted = origin+2*pi*f/Rs*t;
residual = angle(p.*exp(-1j*fitted));
% Whole turns between the unwrapped phase and the complex fit; any change
% along the preamble flags a disagreement.
turns = round((refinement.observed_phase_rad-fitted-residual)/(2*pi));
full_turn_disagreement = any(turns-turns(1)~=0);
refit = acquisition;
refit.total_cfo_hz = acquisition.rough_cfo_hz+f;
refit.phase_origin_rad = origin;
refit.estimated_phase_rad = 2*pi*refit.total_cfo_hz*(0:numel(rx)-1) ...
    /(Rs*cfg.samples_per_symbol)+origin;
refit.rx_carrier_corrected = rx.*exp(-1j*refit.estimated_phase_rad);
end
