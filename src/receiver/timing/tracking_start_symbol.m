function handover_symbol = tracking_start_symbol(cfg,acquisitions,latest_calibration_sample)
%TRACKING_START_SYMBOL First tracking block after the calibration samples exist.
% Before it, the acquisition timing is held; the drift over that hold at
% 20 ppm must stay within 0.015 T (timing:HoldDriftTooLarge otherwise). The
% handover is rounded up to a 16-symbol block boundary and is never before
% symbol 256 (thesis Appendix A.6).
L = cfg.samples_per_symbol;
block = 16;
handover_symbol = ceil((latest_calibration_sample+1)/(L*block))*block;
handover_symbol = max(handover_symbol,256);
% Hold budget: nominal 20 ppm drift since the later X/Y acquisition reference.
reference = max([acquisitions{1}.timing_acquisition.reference_time_symbols, ...
    acquisitions{2}.timing_acquisition.reference_time_symbols]);
drift_reference = max(0,handover_symbol-reference)*20e-6;
assert(drift_reference<=.015,'timing:HoldDriftTooLarge', ...
    'Drift over the acquisition hold, %.6fT at 20 ppm, exceeds 0.015T.',drift_reference);
end
