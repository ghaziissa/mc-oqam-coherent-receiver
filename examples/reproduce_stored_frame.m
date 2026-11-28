function out = reproduce_stored_frame(key)
%REPRODUCE_STORED_FRAME Rerun a stored fixture frame and check its result.
% The fixture holds a configuration, its post-CDE samples and the expected
% M-BPS error count; the rerun must reproduce both exactly.
if nargin < 1, key = "frame_10000km_6dB_rotating"; end
root = fileparts(fileparts(mfilename('fullpath')));
z = load(fullfile(root,'validation','fixtures',key+".mat"));
cfg = z.job.cfg;
cfg.motion = z.job.motion;
cfg.polarization_compensation.mode = "sliding_window_tracking";
cfg.run_receiver = true;
% Two checks: the regenerated post-CDE samples equal the stored frame bit for
% bit, and the M-BPS error and bit counts equal the stored result.
out = simulate_and_receive(cfg);
assert(isequaln(out.stages.after_cde_xy,z.r),'receiver:StoredFrameSampleMismatch', ...
    'Fixture %s: simulated samples differ from the stored frame.',key);
assert(out.completion.completed && out.error_counts.mbps.pooled==z.expected_score.mbps_errors ...
    && out.error_counts.mbps.evaluated_bits_pooled==z.expected_score.mbps_bits, ...
    'receiver:StoredFrameOutputMismatch','Fixture %s: M-BPS errors differ.',key);
fprintf('%s: %d errors / %d evaluated M-BPS bits\n',key, ...
    out.error_counts.mbps.pooled,out.error_counts.mbps.evaluated_bits_pooled);
end
