function timing = track_timing(streams,cfg,calibration,handover_symbol,long_phase_context)
%TRACK_TIMING Joint X/Y Gardner PI timing loop on 16-symbol blocks.
% Before the handover block the acquisition timing is held. Afterwards the
% phase-protected detector outputs of the eligible polarizations drive the
% PI loop (Kp = 0.03, Ki = 2.5e-4, |step| < 0.05 T). Each step applies from
% the first block whose samples it did not need, so the loop is causal and
% has its real latency.

%% 1. Block layout: 16-symbol blocks between 2*RRC-span (64-symbol) guards;
%  every block starts at the common acquisition timing
guard = 2*cfg.rrc_span_symbols;
block = 16;
nblocks = floor((cfg.number_of_symbols-2*guard)/block);
starts = guard+(0:nblocks-1)*block;
tau_schedule = repmat(calibration.tau_common,1,nblocks);
tau_used = zeros(1,nblocks);
phase_rad = NaN(2,nblocks);
YI = {complex(zeros(3,nblocks*block)),complex(zeros(3,nblocks*block))};
YQ = YI;
integrator = 0;

%% 2. Loop over blocks: extract the rails at the scheduled timing, then update
for b = 1:nblocks
    tau = tau_schedule(b);
    tau_used(b) = tau;
    symbols = starts(b)+(0:block-1);
    post_handover = starts(b)>=handover_symbol;
    raw_xy = NaN(2,1);
    latest = -Inf;
    % Rails of both polarizations at this block's scheduled correction tau.
    for branch = 1:2
        obs = timing_observation(streams{branch},cfg,tau,symbols,post_handover,long_phase_context);
        columns = (b-1)*block+(1:block);
        YI{branch}(:,columns) = obs.YI;
        YQ{branch}(:,columns) = obs.YQ;
        latest = max(latest,obs.latest_raw_sample);
        if post_handover && calibration.eligible(branch)
            raw_xy(branch) = obs.ted;
            phase_rad(branch,b) = obs.phase_rad;
        end
    end
    if ~post_handover, continue; end
    % Normalized error epsilon (u_q in thesis Eq. 3.20): minus the mean of the
    % eligible polarizations' detector outputs d_pq, divided by Kd.
    epsilon = -mean(raw_xy(calibration.eligible))/calibration.joint_Kd;
    % PI loop filter (thesis Eq. 3.21: Kp = 0.03, Ki = 2.5e-4) and the step guard.
    integrator = integrator+2.5e-4*epsilon;
    step = .03*epsilon+integrator;
    assert(abs(step)<.05,'timing:StepGuard', ...
        'Timing step %.6fT exceeds 0.05T.',step);
    % Apply the step to all blocks from the first one whose samples this
    % update did not need (causal latency).
    target_symbol = ceil((latest+1)/(cfg.samples_per_symbol*block))*block;
    target = find(starts>=target_symbol,1,'first');
    if ~isempty(target), tau_schedule(target:end) = tau_schedule(target:end)+step; end
end

%% 3. Physical strobe times (symbols) of every rail, used by the carrier recovery
% Rx matched-filter delay 16 T + applied tau + stagger (I at +T/2 on the edges).
symbol_indices = guard:guard+nblocks*block-1;
tau_per_symbol = repelem(tau_used,block);
physical_i = zeros(3,numel(symbol_indices));
physical_q = physical_i;
for position = 1:3
    alpha = double(mod(cfg.subcarriers(position),2)~=0);
    common = symbol_indices+cfg.rrc_span_symbols/2+tau_per_symbol;
    physical_i(position,:) = common+alpha/2;
    physical_q(position,:) = common+(1-alpha)/2;
end
timing = struct('YI',{YI},'YQ',{YQ},'symbol_indices',symbol_indices, ...
    'physical_times_I',physical_i,'physical_times_Q',physical_q, ...
    'tau_used',tau_used,'phase_rad_xy',phase_rad,'block_start_symbols',starts, ...
    'block_midpoint_symbols',starts+(block-1)/2, ...
    'post_handover_block_mask',starts>=handover_symbol);
end
