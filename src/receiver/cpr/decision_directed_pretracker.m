function pretrack = decision_directed_pretracker(U, t_half, phase_gain, frequency_gain)
%DECISION_DIRECTED_PRETRACKER Second-order decision-directed phase loop.
% One loop on the three combined active axes, binary real-axis decisions,
% gains K_phi (phase) and K_f (frequency, per T). Time is in symbol periods.
% Each half-symbol step: predict, decide on the predicted rotation, average the
% decision-stripped samples of the three subcarriers, and correct the phase and
% frequency states with the angle of the innovation.
number_of_half_symbols = numel(t_half);
phase_half = zeros(1, number_of_half_symbols);
phase_state = 0;
frequency_state = 0;
previous_time = t_half(1)-median(diff(t_half));
for half_index = 1:number_of_half_symbols
    delta_time_symbols = t_half(half_index)-previous_time;
    phase_prediction = phase_state+frequency_state*delta_time_symbols;
    rotated_for_decision = U(:, half_index)*exp(-1j*phase_prediction);
    % Exactly zero is decided +1 so no branch drops out of the combining.
    decision = ones(3, 1);
    decision(real(rotated_for_decision) < 0) = -1;
    common_phasor = mean(decision.*U(:, half_index));
    innovation = angle(common_phasor*exp(-1j*phase_prediction));
    phase_state = phase_prediction+phase_gain*innovation;
    frequency_state = frequency_state+frequency_gain*innovation/delta_time_symbols;
    phase_half(half_index) = phase_state;
    previous_time = t_half(half_index);
end
pretrack = struct('phase_half', phase_half, 't_half', t_half);
end
