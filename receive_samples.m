function [out,fallbacks] = receive_samples(r,context)
%RECEIVE_SAMPLES Receive one post-CD-compensation frame (public interface).
% R is one complete frame after CD compensation: X/Y rows, 4 samples per
% symbol (2x32898 for the default 8192-symbol frame). CONTEXT holds what the
% receiver may know:
%   receiver_settings   rates, frame geometry, known CD and optical carrier
%   known_preamble      known X/Y edge-preamble symbols
%   correction_settings correction_settings.enable_cfo_cd_delay switches the
%                       CFO-induced CD delay correction
%   cde_filter          the known CD-compensation filter and crop (shapes the
%                       noise profile used by the polarization tracking)
% Chain: sliding window tracking -> X/Y order from the preamble -> receive_frame.
% No simulation truth is used. FALLBACKS reports which fallbacks fired.
% MATLAB searches the current folder before the path, so this function runs
% from its own folder to avoid picking up helpers of the same name elsewhere.

%% 1. Run from this folder with only this package on the path (restored on exit)
previous_directory = pwd;
previous_path = path;
restore = onCleanup(@()restore_environment(previous_directory,previous_path));
cd(fileparts(mfilename('fullpath')));
setup_receiver();

%% 2. Check the frame geometry
% One frame has the transmitter's full-convolution length 4*(Nsym + 32) + 2
% samples: 32-symbol RRC span plus the T/2 I/Q stagger.
settings = context.receiver_settings;
expected_samples = 4*(settings.number_of_symbols+settings.rrc_span_symbols)+2;
assert(settings.samples_per_symbol==4 && settings.number_of_symbols>=2209 ...
    && settings.number_of_symbols==floor(settings.number_of_symbols) ...
    && settings.rrc_span_symbols==32 && settings.preamble_symbols==128 ...
    && isequal(settings.subcarriers,[-1 0 1]) ...
    && isnumeric(r) && isequal(size(r),[2 expected_samples]) && all(isfinite(r),'all'), ...
    'receiver:InputGeometry', ...
    ['The receiver expects one complete 4-SPS frame with the declared symbol count, ' ...
    '32-symbol pulse span and 128-symbol preamble.']);

%% 3. Polarization: sliding window tracking; if it fails, OUT reports why
[y,polarization,W] = sliding_window_tracking(r,settings,context.cde_filter);
out = struct('polarization',polarization,'equalizers',W,'waveform',y, ...
    'receiver',struct('completed',false, ...
    'termination_identifier',"slidingWindow:NoPolarizationOutput", ...
    'termination_message',"No polarization output"));
fallbacks = struct('full_turn_refit',false,'joint_reacquisition',false, ...
    'second_timing_pass',false);
if ~polarization.completed, return; end
% Resolve the X/Y order from the known preamble and apply it to the waveform,
% the equalizers and the interpolation knots of the tracking.
P = resolve_xy_order(y,settings,context.known_preamble);
out.waveform = P*y;
out.equalizers = pagemtimes(P,W);
out.polarization.knots = pagemtimes(P,polarization.knots);

%% 4. Receiver: CFO, timing acquisition and tracking, carrier recovery
[out.receiver,fallbacks] = receive_frame(out.waveform,settings, ...
    context.known_preamble,context.correction_settings);
end

function restore_environment(directory,search_path)
cd(directory);
path(search_path);
end
