function summary = example_small_ber_sweep()
%EXAMPLE_SMALL_BER_SWEEP Two-point deterministic M-BPS demonstration.

setup_receiver();
snr_db = [8 10];
errors = zeros(size(snr_db));
bits = zeros(size(snr_db));
completed = false(size(snr_db));
% One paired-seed configuration per SNR point (seeds 7001 and 7002).
for k = 1:numel(snr_db)
    cfg = default_configuration(7000+k);
    cfg.electrical_snr_db = snr_db(k);
    out = simulate_and_receive(cfg);
    completed(k) = out.completion.completed;
    if completed(k)
        errors(k) = out.error_counts.mbps.pooled;
        bits(k) = out.error_counts.mbps.evaluated_bits_pooled;
    end
end
% BER is NaN where no frame completed (no invented errors).
ber = errors./bits;
ber(bits == 0) = NaN;
summary = table(snr_db.',completed.',errors.',bits.',ber.', ...
    'VariableNames',{'ElectricalSNR_dB','Completed','Errors','Bits','BER'});
disp(summary);
end
