function test_receiver()
%TEST_RECEIVER End-to-end receiver gates.

% Noise-free identity channel: M-BPS decodes without error behind the oracle
% and behind sliding window tracking.
clean = default_configuration(5004);
clean.enable_cd = false; clean.enable_cd_compensation = false;
clean.fiber_length_km = 0; clean.jones_matrix = eye(2);
clean.tx_linewidth_hz = 0; clean.lo_linewidth_hz = 0;
clean.cfo_hz = 0; clean.cpo_rad = 0;
clean.timing_offset_symbols = 0; clean.clock_offset_ppm = 0;
clean.electrical_snr_db = Inf;
clean.polarization_compensation.mode = "oracle";
out = simulate_and_receive(clean);
assert(out.completion.completed && out.ber.pooled_by_cpr.mbps == 0, ...
    'receiver:CleanChannelErrors','Clean oracle channel must decode without errors.');
clean.polarization_compensation.mode = "sliding_window_tracking";
out = simulate_and_receive(clean);
assert(out.completion.completed && out.ber.pooled_by_cpr.mbps == 0, ...
    'receiver:CleanChannelErrors', ...
    'Clean channel with sliding window tracking must decode M-BPS without errors.');

% 100 km CD/CDE, rotated J, SNR 12 dB: every polarization method completes,
% the CFO-CD correction is active and M-BPS scores the full payload.
for mode = ["oracle","preamble","blind_stokes","sliding_window_tracking"]
    cfg = default_configuration(5004);
    cfg.electrical_snr_db = 12;
    cfg.polarization_compensation.mode = mode;
    out = simulate_and_receive(cfg);
    assert(out.completion.completed && out.cfo_cd_correction.farrow_selection_T ~= 0 ...
        && out.ber.evaluated_bits_by_cpr.mbps == 95916 ...
        && out.ber.pooled_by_cpr.mbps < 1e-2,'receiver:RepresentativeLink', ...
        'Representative 100 km link failed for %s.',mode);
end

% Regression: seed 5005, 10,000 km, SNR 11 dB (previously a false lock).
stress = default_configuration(5005);
stress.polarization_compensation.mode = "oracle";
stress.electrical_snr_db = 11; stress.fiber_length_km = 10000;
stress.jones_matrix = eye(2);
out = simulate_and_receive(stress);
assert(out.completion.completed && out.error_counts.mbps.x == 3 ...
    && out.error_counts.mbps.y == 2 && out.timing.rms_corrected_truth_T < .05, ...
    'receiver:Seed5005Regression','Seed 5005 must give 3/2 M-BPS errors with locked timing.');
end
