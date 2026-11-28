function [equalizer_raw,diagnostics] = estimate_blind_stokes(receiver_input_xy,receiver_settings,o)
%ESTIMATE_BLIND_STOKES Closed-form blind static demultiplexer (thesis Sec. 4.4).
% For unitary W, the CMA cost depends on W only through E[(n'q)^2], where q is
% the received Stokes vector and n the output axis on the Poincare sphere, so
% the global CMA solution is the minimum eigenvector of E[q q']. One window of
% O.observation_symbols symbols (default start: RRC half span); the estimate is
% rejected on a small eigenvalue gap, correlated outputs or power collapse.
% The X/Y labelling is left to the caller.

%% 1. Stokes second-moment matrix over the observation window
L = receiver_settings.samples_per_symbol;
if isempty(o.observation_start_sample_zero_based)
    first_zero_based = receiver_settings.rrc_span_symbols*L/2;
else
    first_zero_based = o.observation_start_sample_zero_based;
end
sample_count = o.observation_symbols*L;
observation = receiver_input_xy(:,first_zero_based+(1:sample_count));
a = observation(1,:);
b = observation(2,:);
stokes = [2*real(conj(a).*b);2*imag(conj(a).*b);abs(a).^2-abs(b).^2];
second_moment = real(stokes*stokes.'/sample_count);
second_moment = (second_moment+second_moment.')/2;

%% 2. Axis = eigenvector of the smallest eigenvalue; relative gap to the next
[axes,eigenvalues] = eig(second_moment,'vector');
[eigenvalues,order] = sort(real(eigenvalues),'ascend');
relative_eigenvalue_gap = (eigenvalues(2)-eigenvalues(1))/max(eigenvalues(3),realmin);
candidate_W = stokes_axis_equalizer(real(axes(:,order(1))));

%% 3. Output checks: power balance and cross-correlation of the two outputs
output = candidate_W*observation;
output_power = mean(abs(output).^2,2);
output_power_ratio = min(output_power)/max(output_power);
centered = output-mean(output,2);
denominator = sqrt(sum(abs(centered(1,:)).^2)*sum(abs(centered(2,:)).^2));
if denominator>0 && isfinite(denominator)
    output_cross_correlation = abs(centered(1,:)*centered(2,:)')/denominator;
else
    output_cross_correlation = Inf;
end

%% 4. Accept, or report the first failed check
equalizer_raw = [];
diagnostics = struct('mode',"blind_stokes",'completed',false, ...
    'termination_identifier',"",'termination_message',"", ...
    'relative_eigenvalue_gap',relative_eigenvalue_gap, ...
    'output_cross_correlation',output_cross_correlation, ...
    'output_power_ratio',output_power_ratio);
if relative_eigenvalue_gap<o.minimum_relative_eigenvalue_gap
    diagnostics.termination_identifier = "polarization:BlindStokesEigenvalueGapInsufficient";
    diagnostics.termination_message = sprintf( ...
        'Relative Stokes eigenvalue gap %.6g is below threshold %.6g.', ...
        relative_eigenvalue_gap,o.minimum_relative_eigenvalue_gap);
elseif ~isfinite(output_cross_correlation) ...
        || output_cross_correlation>o.maximum_output_cross_correlation
    diagnostics.termination_identifier = "polarization:BlindStokesOutputsCorrelated";
    diagnostics.termination_message = sprintf( ...
        'Blind output correlation %.6g exceeds threshold %.6g.', ...
        output_cross_correlation,o.maximum_output_cross_correlation);
elseif output_power_ratio<o.minimum_output_power_ratio
    diagnostics.termination_identifier = "polarization:BlindStokesOutputPowerCollapse";
    diagnostics.termination_message = sprintf( ...
        'Blind output power ratio %.6g is below threshold %.6g.', ...
        output_power_ratio,o.minimum_output_power_ratio);
else
    equalizer_raw = candidate_W;
    diagnostics.completed = true;
    diagnostics.termination_identifier = "polarization:BlindStokesComplete";
end
end
