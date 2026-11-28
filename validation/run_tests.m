function run_tests()
%RUN_TESTS Run all tests and fixture regressions.
% Any failure throws.
previous_directory = pwd;
restore = onCleanup(@()cd(previous_directory));
cd(fileparts(fileparts(mfilename('fullpath'))));
setup_receiver();
% 1. Unit, block and API tests
for test = ["test_blocks","test_receiver", ...
        "test_polarization_estimators","test_api_contracts"]
    started = tic;
    feval(test);
    fprintf('%-40s PASS (%.1f s)\n',test,toc(started));
end
% 2. Fixture regressions: each stored frame must be reproduced exactly
for key = ["frame_10000km_6dB_rotating","frame_1000km_7dB","frame_10000km_12dB", ...
        "frame_100km_7dB","frame_1000km_2dB"]
    reproduce_stored_frame(key);
end
fprintf('All receiver checks passed.\n');
end
