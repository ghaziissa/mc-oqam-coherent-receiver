function [corrected, latest_raw_sample] = farrow_interpolator( ...
    stream, sample_grid_4sps, tau_symbols, samples_per_symbol)
%FARROW_INTERPOLATOR Four-tap cubic Lagrange read of an interpolated stream.
% SAMPLE_GRID_4SPS is zero-based at 4 SPS; positive TAU_SYMBOLS reads later.
% LATEST_RAW_SAMPLE is the last input sample the output depends on. Reading
% outside the stream raises timing:InterpolatorSampleUnavailable, which ends the
% timing-calibration retries.

% Split the correction (in 8-SPS samples) into an integer q0 and a fraction mu
% in [0,1) (thesis Eq. A.2); one tau for the whole grid.
factor = 2;
p0 = factor*tau_symbols*samples_per_symbol;
q0 = floor(p0);
mu = p0-q0;
tap_positions = [-1 0 1 2];
corrected = complex(zeros(size(sample_grid_4sps)));
% Lagrange weights c_r(mu) for nodes r = -1, 0, 1, 2 (thesis Eq. A.4).
for tap = 1:4
    coefficient = 1;
    for other = 1:4
        if other ~= tap
            coefficient = coefficient*(mu-tap_positions(other)) ...
                /(tap_positions(tap)-tap_positions(other));
        end
    end
    % 8-SPS sample read by this tap: 2x the 4-SPS grid position, plus the
    % integer shift, the node offset and the FIR group delay.
    delayed_index = factor*sample_grid_4sps+q0+tap_positions(tap) ...
        +stream.group_delay_output_samples;
    assert(all(delayed_index >= 0) ...
        && all(delayed_index < numel(stream.samples)), ...
        'timing:InterpolatorSampleUnavailable', ...
        'A requested Farrow context sample is not causally available.');
    corrected = corrected+coefficient*stream.samples(delayed_index+1);
end
% Last raw (4-SPS) input sample used, for causal feedback scheduling.
latest_raw_sample = min(floor(max(delayed_index)/factor), ...
    stream.input_sample_count-1);
end
