function [output_xy,phase] = apply_tx_laser_phase_noise(input_xy,cfg)
%APPLY_TX_LASER_PHASE_NOISE Common Wiener phase of the Tx laser, before CD.
% Wiener phase with increment variance 2*pi*linewidth*dt, starting at 0.
dt=1/(cfg.symbol_rate*cfg.samples_per_symbol);
increment_variance=2*pi*cfg.tx_linewidth_hz*dt;
stream=RandStream('mt19937ar','Seed',cfg.tx_phase_noise_seed);
increments=sqrt(increment_variance)*randn(stream,1,size(input_xy,2)-1);
phase=[0 cumsum(increments)];
output_xy=input_xy.*exp(1j*phase);
end
