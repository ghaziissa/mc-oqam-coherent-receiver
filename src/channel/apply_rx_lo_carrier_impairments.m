function [output_xy,truth] = apply_rx_lo_carrier_impairments( ...
    input_xy,relative_index,original_length,padding,cfg)
%APPLY_RX_LO_CARRIER_IMPAIRMENTS LO Wiener phase, CFO and CPO common to X/Y.
% Receiver convention exp(j*(2*pi*CFO*t+CPO-theta_LO)). The Wiener phase is
% drawn on the frame and extended with independent increments into the guard.
% truth.lo_phase_rad: LO phase on the frame; truth.applied_phase_guarded_rad:
% total phase applied to the guarded record.
Fs=cfg.symbol_rate*cfg.samples_per_symbol; dt=1/Fs;
variance=2*pi*cfg.lo_linewidth_hz*dt;
stream=RandStream('mt19937ar','Seed',cfg.lo_phase_noise_seed);
increments=sqrt(variance)*randn(stream,1,original_length-1);
phase=[0 cumsum(increments)];
phase_guarded=extend_wiener(phase,sqrt(variance),padding, ...
    cfg.lo_phase_noise_seed+30000);
% CFO ramp and CPO on the shared time axis; the LO phase enters with a minus sign.
deterministic=2*pi*cfg.cfo_hz*relative_index/Fs+cfg.cpo_rad;
applied_phase=deterministic-phase_guarded;
output_xy=input_xy.*exp(1j*applied_phase);
truth=struct('lo_phase_rad',phase,'applied_phase_guarded_rad',applied_phase);
end

function guarded=extend_wiener(center,stddev,padding,seed)
% Extend a Wiener path backwards and forwards with independent increments.
if padding==0, guarded=center; return; end
stream=RandStream('mt19937ar','Seed',seed);
left=stddev*randn(stream,1,padding);
right=stddev*randn(stream,1,padding);
left_phase=center(1)-fliplr(cumsum(fliplr(left)));
right_phase=center(end)+cumsum(right);
guarded=[left_phase center right_phase];
end
