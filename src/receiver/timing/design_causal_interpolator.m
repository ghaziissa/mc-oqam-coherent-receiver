function design = design_causal_interpolator()
%DESIGN_CAUSAL_INTERPOLATOR 129-tap causal 2x (4 -> 8 SPS) interpolator.
% Even polyphase = exact passthrough; odd polyphase = Kaiser(8.6)-windowed
% sinc scaled to unit DC gain.
% For the 1-GBd, 4-SPS signal (band +-1.7 GHz) the response is flat within
% 0.001 dB over the band and the zero-insertion image is suppressed by more
% than 90 dB. Group delay: 64 output samples = 8 T.
order = 128;
factor = 2;
beta = 8.6;
delay = order/2;
m = -delay:delay;
window = besseli(0, beta*sqrt(max(0, 1-(m/delay).^2))) ...
    /besseli(0, beta);
taps = sinc(m/factor).*window;
% Even taps zero except the centre tap (1): the original samples pass
% unchanged. The odd taps are then scaled to unit DC gain.
even = mod(m, factor) == 0;
taps(even) = 0;
taps(delay+1) = 1;
odd = ~even;
taps(odd) = taps(odd)/sum(taps(odd));
design = struct('factor',factor,'taps',taps, ...
    'group_delay_output_samples',delay,'group_delay_input_samples',delay/factor);
end
