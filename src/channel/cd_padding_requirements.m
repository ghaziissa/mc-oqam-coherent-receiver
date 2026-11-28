function samples_per_side = cd_padding_requirements(Parameters, SPS)
%CD_PADDING_REQUIREMENTS Zero guard (samples per side) for the finite CD/CDE FFTs.
% The full CD_compensation delay span 2*|CD|*c*(Fs/f0)^2*(2/SPS) plus a
% 16-symbol numerical guard, rounded up to a whole symbol.
sample_rate_hz = SPS*Parameters.Rs;
differential_delay_span_samples = 2*abs(Parameters.CD) ...
    *299792458*(sample_rate_hz/Parameters.f0)^2*(2/SPS);
numerical_guard_symbols = 16;
samples_per_side = SPS*ceil(( ...
    differential_delay_span_samples+numerical_guard_symbols*SPS)/SPS);
end
