function [receiver,full_turn_refit] = first_receiver_pass(rx,cfg,known_preamble,enable_delay)
%FIRST_RECEIVER_PASS First receiver pass, with the full-turn carrier refit.
% Common coarse CFO -> CFO-induced CD delay correction -> preamble acquisition
% of each polarization (unwrapped carrier fit) -> timing and carrier-phase
% recovery. If the preamble phase of either polarization winds by a full turn
% differently under the complex-profile fit, a common complex CFO redoes the
% delay correction and the acquisition.

%% 1. Common coarse CFO (mean of the X/Y lag estimates), CFO-induced CD delay
%  correction and preamble acquisition per polarization; any failure ends here
full_turn_refit = false;
try
    design = design_causal_interpolator();
    coarse_cfo = mean([preamble_lag_cfo(rx(1,:),cfg,known_preamble.x), ...
        preamble_lag_cfo(rx(2,:),cfg,known_preamble.y)]);
    [corrected_input,delay] = correct_cfo_cd_delay(rx,cfg,coarse_cfo,enable_delay);
    acquisition = {preamble_acquisition(corrected_input(1,:),cfg,known_preamble.x,design,"unwrap"), ...
        preamble_acquisition(corrected_input(2,:),cfg,known_preamble.y,design,"unwrap")};
catch exception
    receiver = struct('completed',false, ...
        'termination_identifier',string(exception.identifier), ...
        'termination_message',string(exception.message),'acquisition_xy',{{}});
    return
end

%% 2. Timing and carrier recovery; then check both polarizations for a
%  full-turn disagreement between the two carrier fits
receiver = receive_after_acquisition(corrected_input,cfg,known_preamble,acquisition, ...
    coarse_cfo,delay,false);
[~,full_turn_x] = refit_acquisition_carrier(acquisition{1},corrected_input(1,:),cfg);
[~,full_turn_y] = refit_acquisition_carrier(acquisition{2},corrected_input(2,:),cfg);
full_turn_refit = full_turn_x || full_turn_y;
if ~full_turn_refit, return; end

%% 3. Full-turn refit: common complex CFO, new delay correction, complex-fit acquisition
[corrected_input,delay] = correct_cfo_cd_delay(rx,cfg, ...
    common_complex_cfo(acquisition,cfg),enable_delay);
acquisition = {preamble_acquisition(corrected_input(1,:),cfg,known_preamble.x,design,"complex"), ...
    preamble_acquisition(corrected_input(2,:),cfg,known_preamble.y,design,"complex")};
receiver = receive_after_acquisition(corrected_input,cfg,known_preamble,acquisition, ...
    coarse_cfo,delay,false);
end
