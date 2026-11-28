function test_api_contracts()
%TEST_API_CONTRACTS Public APIs isolate legacy helpers and preserve controls.
% A temporary "shadow" folder holds a fake legacy helper; on exit the caller's
% folder and path are restored and the shadow folder is deleted.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
previous_directory = pwd; previous_path = path;
shadow = tempname; mkdir(shadow);
restore = onCleanup(@()restore_environment(previous_directory,previous_path,shadow));
cd(root); setup_receiver();
simulate = @simulate_and_receive; receive = @receive_samples;
cfg = default_configuration();
baseline = simulate(cfg);
assert(baseline.completion.completed);

% A legacy helper in the caller's cwd must never be selected by either API.
fid = fopen(fullfile(shadow,'decision_directed_pretracker.m'),'w');
fprintf(fid,'function varargout=decision_directed_pretracker(varargin)\nerror(''test:ShadowCalled'',''Legacy helper selected.'');\nend\n');
fclose(fid);
cd(shadow); addpath(shadow,'-begin'); caller_path = path;
out = simulate(cfg);
assert(isequaln(out.receiver,baseline.receiver) && isequaln(out.stages,baseline.stages));
assert(strcmp(pwd,shadow) && strcmp(path,caller_path),'receiver:CallerEnvironmentChanged');
[received,fallbacks] = receive(baseline.stages.after_cde_xy,baseline.context);
assert(isequaln(received,baseline.receiver_output) && isequaln(fallbacks,baseline.fallbacks));
assert(strcmp(pwd,shadow) && strcmp(path,caller_path),'receiver:CallerEnvironmentChanged');
assert_throws(@()receive(zeros(2,10),baseline.context),'receiver:InputGeometry');
assert(strcmp(pwd,shadow) && strcmp(path,caller_path),'receiver:ExceptionChangedEnvironment');

% Bypass removes the receiver inverse only; the physical Jones mixing remains.
cfg.polarization_compensation.mode = "oracle"; cfg.enable_jones_compensation = false;
out = simulate(cfg);
assert(out.completion.completed && isequaln(out.stages.receiver_input_xy,out.stages.after_cde_xy) ...
    && isequal(out.polarization.equalizer_matrix,eye(2)) ...
    && ~isequaln(out.stages.after_jones_xy,out.stages.after_cd_xy) ...
    && out.error_counts.mbps.pooled==48782,'receiver:OracleBypassChanged');
cfg.polarization_compensation.mode = "sliding_window_tracking";
assert_throws(@()simulate(cfg),'receiver:ConflictingPolarizationEnableFlags');
assert(strcmp(pwd,shadow) && strcmp(path,caller_path),'receiver:ExceptionChangedEnvironment');
end

function assert_throws(action,identifier)
% Passes only if ACTION throws an error with exactly IDENTIFIER.
try
    action();
catch exception
    assert(strcmp(exception.identifier,identifier)); return
end
error('receiver:ExpectedRejection','Expected %s.',identifier);
end

function restore_environment(directory,search_path,shadow)
% Restore the caller's folder and path, and delete the shadow folder.
cd(directory); path(search_path); rmdir(shadow,'s');
end
