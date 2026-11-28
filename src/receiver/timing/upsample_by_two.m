function stream = upsample_by_two(rx, design)
%UPSAMPLE_BY_TWO Causal 2x interpolation of a 4-SPS row vector.
% OUTPUT stream.samples: 8-SPS samples delayed by group_delay_output_samples
% (64); the Farrow read adds this delay back when it indexes the stream.
if nargin < 2, design = design_causal_interpolator(); end
zero_stuffed = complex(zeros(1, design.factor*numel(rx)));
zero_stuffed(1:design.factor:end) = rx;
% Zero insertion, then the causal FIR (filter keeps the record length).
stream = struct('samples', filter(design.taps, 1, zero_stuffed), ...
    'group_delay_output_samples', design.group_delay_output_samples, ...
    'input_sample_count', numel(rx));
end
