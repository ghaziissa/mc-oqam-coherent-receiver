function root = setup_receiver()
%SETUP_RECEIVER Add the receiver code to the MATLAB path.
% Adds the package root, every folder under src/, examples/ and the two
% validation folders. Returns the package root folder.
root = fileparts(mfilename('fullpath'));
addpath(root, genpath(fullfile(root,'src')), fullfile(root,'examples'), ...
    fullfile(root,'validation'), fullfile(root,'validation','tests'));
end
