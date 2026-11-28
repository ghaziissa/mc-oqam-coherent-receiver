function outputs = carrier_phase_recovery(rails,known_preamble,cfg)
%CARRIER_PHASE_RECOVERY Decision-directed pretracker, then M-BPS (thesis Sec. 2.6).
% The pretracker removes the slow common phase of the three subcarriers; M-BPS
% then estimates the remaining phase of every symbol. The full-frame integer-pi
% correction of the M-BPS output follows in receive_frame.

%% 1. Decision-directed pretracker on the chronological active-axis sequence,
%  then remove its phase from every rail
[U,t_half] = serialize_oqam_active_axes(rails.YI,rails.YQ,cfg.subcarriers, ...
    rails.physical_times_I,rails.physical_times_Q);
pretrack = decision_directed_pretracker(U,t_half,.05,1e-5);
[YI,YQ] = deserialize_oqam_active_axes(U.*exp(-1j*pretrack.phase_half),cfg.subcarriers);

%% 2. Modified blind phase search (M-BPS)
mbps = joint_oqam_mbps(YI,YQ,known_preamble,rails.symbol_indices,cfg.preamble_symbols);
outputs = struct('mbps',mbps,'causal_pretracker',pretrack, ...
    'cpr_input_rails',struct('YI',YI,'YQ',YQ));
end
