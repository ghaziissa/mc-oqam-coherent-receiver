function acquisition = preamble_acquisition(rx,cfg,preamble,design,carrier_fit)
%PREAMBLE_ACQUISITION Known-preamble CFO, timing and carrier phase of one polarization.
% Coarse lag CFO -> fractional timing scan (thesis Eq. 3.17) -> carrier phase
% and frequency fit on the edge preamble; then the whole buffered frame is
% derotated.
% CARRIER_FIT "unwrap": weighted LS line through the unwrapped phase (first pass).
% CARRIER_FIT "complex": constant-amplitude complex-profile fit (full-turn refit).

%% 1. Coarse CFO from lag-one preamble products, then remove it
L = cfg.samples_per_symbol;
h = rrc_pulse(cfg.rrc_rolloff,cfg.rrc_span_symbols,L);
rough_symbols = 8:cfg.preamble_symbols-9;
rough_cfo = preamble_lag_cfo(rx,cfg,preamble);
sample_index = 0:numel(rx)-1;
rx_rough = rx.*exp(-1j*2*pi*rough_cfo*sample_index/cfg.sample_rate);
rough_stream = upsample_by_two(rx_rough,design);

%% 2. Timing acquisition: 32-point scan of the preamble metric, then a
%  parabolic refinement through the peak and its cyclic neighbours (thesis Eq. A.7)
[delay_grid,metric] = acquisition_metric(rough_stream,cfg,preamble,h,rough_symbols);
[~,peak_index] = max(metric);
left = mod(peak_index-2,numel(metric))+1;
right = mod(peak_index,numel(metric))+1;
denominator = metric(left)-2*metric(peak_index)+metric(right);
if denominator<0
    offset = .5*(metric(left)-metric(right))/denominator;
    offset = min(max(offset,-.5),.5);
else
    offset = 0;
end
tau = delay_grid(peak_index)+offset/32;
tau = mod(tau+.5,1)-.5;

%% 3. Carrier phase and frequency from the preamble phasors at the acquired timing
% Strobe times (symbols): the receive matched filter adds 16 T; Q at m, I at m + 1/2.
carrier_symbols = 4:cfg.preamble_symbols-5;
phasor = carrier_phasors(extract_rails(rough_stream,cfg,tau,carrier_symbols), ...
    preamble,carrier_symbols);
q_time = carrier_symbols+16+tau;
i_time = q_time+.5;
time = zeros(size(phasor));
time(1:2:end) = q_time;
time(2:2:end) = i_time;
if carrier_fit=="unwrap"
    phase = unwrap(angle(phasor));
    weights = abs(phasor).^2;
    w = sum(weights);
    reference = sum(weights.*time)/w;
    phase_reference = sum(weights.*phase)/w;
    centered = time-reference;
    slope = sum(weights.*centered.*(phase-phase_reference)) ...
        /sum(weights.*centered.^2);
    origin = phase_reference-slope*reference;
    residual_cfo = cfg.symbol_rate*slope/(2*pi);
else
    [residual_cfo,origin] = complex_frequency_fit(phasor,time,cfg.symbol_rate,rough_cfo);
    fitted = origin+2*pi*residual_cfo/cfg.symbol_rate*time;
    residual = angle(phasor.*exp(-1j*fitted));
    phase = fitted+residual;
end

%% 4. Total CFO and phase over the whole buffered frame; derotate it
total_cfo = rough_cfo+residual_cfo;
estimated_phase = 2*pi*total_cfo*sample_index/cfg.sample_rate+origin;
acquisition = struct('rough_cfo_hz',rough_cfo,'total_cfo_hz',total_cfo, ...
    'phase_origin_rad',origin,'estimated_phase_rad',estimated_phase, ...
    'rx_carrier_corrected',rx.*exp(-1j*estimated_phase), ...
    'timing_acquisition',struct('tau_hat_symbols',tau, ...
        'reference_time_symbols',mean(rough_symbols)+16+tau), ...
    'carrier_refinement',struct('known_phasor',phasor,'time_symbols',time, ...
        'observed_phase_rad',phase));
end

function [delay_grid,metric] = acquisition_metric(stream,cfg,preamble,h,symbols)
% Timing metric of thesis Eq. 3.17: nominal Farrow read, matched filter per
% edge subcarrier, then a dense 1/32-T delay scan. At each delay the strobes
% are read by local cubic interpolation, the known preamble signs are removed
% from the I and Q strobes, and the magnitudes of their sums over eight
% 14-symbol segments are added (segment magnitudes tolerate phase drift).
L = cfg.samples_per_symbol;
delay = numel(h)-1;
delay_grid = -.5:1/32:.5-1/32;
maximum_position = max(symbols)*L+delay+L/2+max(delay_grid)*L;
grid = 0:floor(maximum_position)+2;
corrected = farrow_interpolator(stream,grid,0,L);
metric = zeros(size(delay_grid));
columns = symbols+1;
for position = [1 3]
    k = cfg.subcarriers(position);
    branch = conv(corrected.*exp(-1j*2*pi*k*grid/L),h);
    alpha = double(mod(k,2)~=0);
    for d = 1:numel(delay_grid)
        base = symbols*L+delay+delay_grid(d)*L;
        yi = local_cubic(branch,base+alpha*L/2);
        yq = local_cubic(branch,base+(1-alpha)*L/2);
        value_i = preamble.edge_preamble_i(position,columns).*yi;
        value_q = preamble.edge_preamble_q(position,columns).*yq;
        segments = reshape(value_i-1j*value_q,[],8);
        metric(d) = metric(d)+sum(abs(sum(segments,1)));
    end
end
end

function values = local_cubic(signal,positions_zero_based)
% Four-point cubic Lagrange read at zero-based fractional positions (the same
% weights as farrow_interpolator, here at a different position per sample).
q = floor(positions_zero_based);
mu = positions_zero_based-q;
taps = [-1 0 1 2];
values = complex(zeros(size(positions_zero_based)));
for tap = 1:4
    coefficient = ones(size(mu));
    for other = 1:4
        if other~=tap
            coefficient = coefficient.*(mu-taps(other)) ...
                /(taps(tap)-taps(other));
        end
    end
    values = values+coefficient.*signal(q+taps(tap)+1);
end
end
