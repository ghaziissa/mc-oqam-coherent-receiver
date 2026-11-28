function [output_xy,noise] = add_independent_dualpol_awgn(input_xy,central_indices,cfg)
%ADD_INDEPENDENT_DUALPOL_AWGN Independent complex AWGN on X and Y.
% The variance follows cfg.electrical_snr_db relative to the mean per-polarization
% signal power of the frame; the CD guard gets separately seeded noise.
% The frame and its guards use different seeds, so the noise on the frame
% does not depend on the CD guard length.
power_xy=mean(abs(input_xy(:,central_indices)).^2,2);
signal_power=mean(power_xy);
if isfinite(cfg.electrical_snr_db)
    sigma=sqrt(signal_power/10^(cfg.electrical_snr_db/10));
    padding=central_indices(1)-1;
    central_length=numel(central_indices);
    standard=[guarded_complex_noise(central_length,padding,cfg.awgn_seed_x); ...
        guarded_complex_noise(central_length,padding,cfg.awgn_seed_y)];
else
    sigma=0; standard=zeros(size(input_xy));
end
added=sigma*standard; output_xy=input_xy+added;
noise=struct('standard_deviation',sigma,'samples_xy',added, ...
    'signal_power_per_polarization',signal_power);
end

% Unit-variance complex Gaussian noise: frame part from SEED, guards from SEED+30000.
function noise=guarded_complex_noise(N,padding,seed)
central_stream=RandStream('mt19937ar','Seed',seed);
central=(randn(central_stream,1,N)+1j*randn(central_stream,1,N))/sqrt(2);
if padding>0
    guard_stream=RandStream('mt19937ar','Seed',seed+30000);
    guard=(randn(guard_stream,1,2*padding) ...
        +1j*randn(guard_stream,1,2*padding))/sqrt(2);
    noise=[guard(1:padding),central,guard(padding+1:end)];
else
    noise=central;
end
end
