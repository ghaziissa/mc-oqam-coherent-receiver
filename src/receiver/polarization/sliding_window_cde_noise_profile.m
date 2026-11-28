function f = sliding_window_cde_noise_profile(cde_filter)
%SLIDING_WINDOW_CDE_NOISE_PROFILE Per-sample noise power shape diag(F*F^H) of
% the known finite CD compensation and crop (all ones without it), used by the
% sliding window tracking (thesis Appendix B.3). CDE_FILTER: enabled,
% input_length, output_indices, samples_per_symbol, parameters (Rs, f0, CD).
N = cde_filter.input_length;
idx = cde_filter.output_indices;
p = cde_filter.parameters;
if ~cde_filter.enabled || p.CD==0, f = ones(1,numel(idx)); return; end
% Same FFT length and symmetric embedding as CD_compensation.
[~,E] = log2(N+1);
M = 2^E;
first = floor((M-N)/2);
fs = cde_filter.samples_per_symbol*p.Rs;
H = exp(-1j*pi*299792458*p.CD*((-M/2:M/2-1)*fs/M/p.f0).^2);
h = ifft(ifftshift(H));
mask = zeros(1,M);
mask(first+(1:N)) = 1;
% Noise power at each output sample of the finite CD compensation: sum of
% |h|^2 over the non-zero input samples (circular convolution of |h|^2 with
% the input mask).
allrows = real(ifft(fft(abs(h).^2).*fft(mask)));
f = allrows(first+idx);
end
