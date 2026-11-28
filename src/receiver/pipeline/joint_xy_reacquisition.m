function receiver = joint_xy_reacquisition(rx,cfg,known_preamble,enable_delay,initial)
%JOINT_XY_REACQUISITION Two-pass joint X/Y preamble timing and CFO re-acquisition.
% Pass 1 uses the corrected input of the first receiver pass; its common CFO
% then redoes the CFO-induced CD delay correction for pass 2, whose receiver
% is returned.
corrected_input = initial.corrected_receiver_input_xy;
acquisition = initial.acquisition_xy;
delay = initial.cfo_cd_delay_correction;
rough_cfo = [acquisition{1}.rough_cfo_hz,acquisition{2}.rough_cfo_hz];
% Each pass: joint profile -> refit both acquisitions at the common timing -> receive.
for pass = 1:2
    [tau,cfo] = joint_preamble_profile(corrected_input,cfg,known_preamble,rough_cfo);
    refit = {refit_acquisition_at_timing(acquisition{1},corrected_input(1,:),cfg, ...
            known_preamble.x,tau,rough_cfo(1)), ...
        refit_acquisition_at_timing(acquisition{2},corrected_input(2,:),cfg, ...
            known_preamble.y,tau,rough_cfo(2))};
    receiver = receive_after_acquisition(corrected_input,cfg,known_preamble,refit, ...
        initial.coarse_cfo_hz,delay,false);
    % After pass 1, redo the CFO-induced CD delay correction with the joint CFO.
    if pass == 1
        [corrected_input,delay] = correct_cfo_cd_delay(rx,cfg,cfo,enable_delay);
        rough_cfo = [cfo cfo];
    end
end
end
