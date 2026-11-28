function metrics = score_receiver_output(receiver,truth)
%SCORE_RECEIVER_OUTPUT Bit errors and EVM of the M-BPS output against the payload.
% Scored symbols: logical index >= 128 (after the preamble), excluding the 7
% edge symbols at each end of the tracked range. If TRUTH also carries the
% injected impairments, the timing error against the nominal clock is scored.
% OUTPUT metrics.x/.y.mbps: bit errors, evaluated bits, BER,
%        errors per subcarrier and EVM; metrics.timing_rms_T, timing_max_abs_T.
metrics=struct('completed',logical(receiver.completed),'timing_rms_T',NaN,'timing_max_abs_T',NaN);
if ~receiver.completed, return; end

%% 1. Timing error against the injected clock (simulation only)
% Reference: static offset + SCO ramp at each block midpoint, plus the
% CFO-induced CD group delay and the receiver's applied CFO-CD correction
% (in symbols). The error is wrapped to [-1/2, 1/2).
if isfield(truth,'injected_true_cfo_hz')
    c0=299792458;
    true_seconds=c0*truth.accumulated_cd_s_per_m*truth.injected_true_cfo_hz/truth.optical_carrier_hz^2;
    applied_T=0;
    if receiver.cfo_cd_delay_correction.enabled
        applied_T=receiver.cfo_cd_delay_correction.applied_physical_delay_T;
    end
    truth_tau=truth.injected_static_timing_offset_T ...
        +truth.injected_clock_offset_ppm*1e-6*receiver.timing.block_midpoint_symbols ...
        +(true_seconds*truth.symbol_rate_hz+applied_T);
    timing_error=mod(receiver.timing.tau_used-truth_tau+.5,1)-.5;
    metrics.timing_rms_T=sqrt(mean(timing_error.^2));
    metrics.timing_max_abs_T=max(abs(timing_error));
end

%% 2. Bit errors and EVM of the M-BPS output
% Scored symbols: after the 128-symbol preamble, excluding 7 symbols at each
% end of the tracked range.
for b=["x","y"]
    item=receiver.(b); indices=item.rails.symbol_indices;
    full_window=false(size(indices)); full_window(8:end-7)=true;
    columns=find(indices>=128&full_window); logical_indices=indices(columns);
    ref_i=truth.("transmitted_i_"+b); ref_q=truth.("transmitted_q_"+b);
    out=item.cprs.mbps;
    symbols=real(out.YI_corrected)+1j*imag(out.YQ_corrected);
    metrics.(b).mbps=score_binary(symbols,ref_i,ref_q,columns,logical_indices);
end
end

function score=score_binary(symbols,ref_i,ref_q,columns,indices)
% Hard sign decisions on each rail against the transmitted +-1 rails;
% 2 bits per symbol per subcarrier.
errors=zeros(1,3); error_energy=zeros(1,3); reference_energy=zeros(1,3);
for sc=1:3
    observed=symbols(sc,columns); ti=ref_i(sc,indices+1); tq=ref_q(sc,indices+1);
    di=ones(size(observed)); di(real(observed)<0)=-1;
    dq=ones(size(observed)); dq(imag(observed)<0)=-1;
    errors(sc)=sum(di~=ti)+sum(dq~=tq);
    target=ti+1j*tq; error_energy(sc)=sum(abs(observed-target).^2);
    reference_energy(sc)=sum(abs(target).^2);
end
bits=2*numel(columns)*3;
score=struct('bit_errors',sum(errors),'total_bits',bits,'ber',sum(errors)/max(bits,1), ...
    'errors_per_subcarrier',errors, ...
    'evm_percent',100*sqrt(sum(error_energy)/max(sum(reference_energy),eps)));
end
