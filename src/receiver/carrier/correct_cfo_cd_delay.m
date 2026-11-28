function [corrected_xy,diagnostics] = correct_cfo_cd_delay( ...
    rx_xy,cfg,estimated_cfo_hz,enabled)
%CORRECT_CFO_CD_DELAY Remove the CFO-induced delay of the known CDE.
% A CFO shifts the signal through forward CD / inverse CDE by
% c*CD*CFO/f0^2 seconds. The buffered frame is re-read later by that amount
% (common to X and Y) with the causal interpolator and a Farrow read.
% INPUT estimated_cfo_hz: coarse CFO; ENABLED: switch from the configuration.
c0=299792458;
cd_accumulated=cfg.known_accumulated_cd_s_per_m;
f0=cfg.known_optical_carrier_hz;
predicted_seconds=c0*cd_accumulated*estimated_cfo_hz/f0^2;
predicted_T=predicted_seconds*cfg.symbol_rate;
if ~enabled || cd_accumulated==0 || estimated_cfo_hz==0
    selection_T=0;
    corrected_xy=rx_xy;
else
    selection_T=predicted_T;
    % 40 zero samples per side cover the interpolator delay and Farrow taps.
    design=design_causal_interpolator();
    padding=40; N=size(rx_xy,2); corrected_xy=complex(zeros(size(rx_xy)));
    for branch=1:2
        stream=upsample_by_two([zeros(1,padding),rx_xy(branch,:),zeros(1,padding)],design);
        corrected_xy(branch,:)=farrow_interpolator(stream,padding+(0:N-1), ...
            selection_T,cfg.samples_per_symbol);
    end
end
% Reading the frame SELECTION_T later advances it by the same amount, hence
% applied_physical_delay_T = -selection_T.
diagnostics=struct('enabled',enabled,'estimated_coarse_cfo_hz',estimated_cfo_hz, ...
    'predicted_delay_T',predicted_T,'farrow_selection_T',selection_T, ...
    'applied_physical_delay_T',-selection_T);
end
