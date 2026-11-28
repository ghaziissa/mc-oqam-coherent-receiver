function [x_cd, guard] = apply_chromatic_dispersion(x, Parameters, SPS, padding_samples)
%APPLY_CHROMATIC_DISPERSION Forward fiber CD on a zero-guarded 2xN record.
% CD_compensation implements H_CDE(f) = exp(-j*pi*c*CD*(f/f0)^2); the forward
% channel is its exact inverse, obtained by calling it with -CD. The padded
% record is kept until the receiver CDE, which crops GUARD.original_indices.
% INPUT x: 2xN (X/Y rows). OUTPUT x_cd: 2x(N+2*padding); GUARD: crop indices.
N = size(x,2);
guarded = [zeros(padding_samples,2); x.'; zeros(padding_samples,2)];
forward = Parameters; forward.CD = -Parameters.CD;
x_cd = CD_compensation(guarded, forward, SPS, false).';
guard = struct('padding_samples_per_side',padding_samples, ...
    'padded_length_samples',N+2*padding_samples, ...
    'original_indices',padding_samples+(1:N));
end
