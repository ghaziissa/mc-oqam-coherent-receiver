function tx = generate_dualpol_mc_oqam(cfg)
%GENERATE_DUALPOL_MC_OQAM Two independent three-subcarrier MC-OQAM frames (X/Y).
% Odd subcarriers carry Q first and I after T/2; the even centre carries I
% first. The two edge subcarriers start with a known random preamble.
% OUTPUT tx.waveform_xy        : 2 x N complex samples at L samples/symbol,
%        N = Nsym*L + (RRC length - 1) + L/2 (full convolution plus stagger)
%        tx.reference_x/_y.i_rails, .q_rails : transmitted +-1 rails (3 x Nsym)
[waveform_x,reference_x] = generate_one(cfg,cfg.data_seed_x);
[waveform_y,reference_y] = generate_one(cfg,cfg.data_seed_y);
tx = struct('waveform_xy',[waveform_x;waveform_y], ...
    'reference_x',reference_x,'reference_y',reference_y);
end

function [waveform,reference] = generate_one(cfg,seed)
% Shape each binary rail with the RRC pulse, delay one rail by T/2 (I on the
% odd/edge subcarriers, Q on the centre) and shift subcarrier k to k*Rs.
L = cfg.samples_per_symbol;
Nsym = cfg.number_of_symbols;
subcarriers = cfg.subcarriers;
Nsc = numel(subcarriers);
half = L/2;
h = transmitter_rrc_pulse(cfg.rrc_rolloff,cfg.rrc_span_symbols,L);
rail_samples = Nsym*L;
shaped_samples = rail_samples+numel(h)-1;
N = shaped_samples+half;
m = 0:N-1;
% Independent +-1 symbols per rail. On the edge subcarriers the first
% preamble_symbols are overwritten by further draws: the known preamble.
stream = RandStream('mt19937ar','Seed',seed);
waveform = complex(zeros(1,N));
i_rails = zeros(Nsc,Nsym);
q_rails = zeros(Nsc,Nsym);
for position = 1:Nsc
    k = subcarriers(position);
    i_symbols = sign(randn(stream,1,Nsym));
    q_symbols = sign(randn(stream,1,Nsym));
    if any(position==[1 Nsc])
        i_symbols(1:cfg.preamble_symbols) = sign(randn(stream,1,cfg.preamble_symbols));
        q_symbols(1:cfg.preamble_symbols) = sign(randn(stream,1,cfg.preamble_symbols));
    end
    i_rails(position,:) = i_symbols;
    q_rails(position,:) = q_symbols;
    % Impulse train at one symbol every L samples, then RRC shaping.
    impulses_i = zeros(1,rail_samples);
    impulses_q = zeros(1,rail_samples);
    impulses_i(1:L:end) = i_symbols;
    impulses_q(1:L:end) = q_symbols;
    shaped_i = conv(impulses_i,h);
    shaped_q = conv(impulses_q,h);
    % Stagger: odd (edge) subcarriers delay I by T/2; the centre delays Q by T/2.
    odd = double(mod(k,2)~=0);
    delay_i = odd*half;
    delay_q = (1-odd)*half;
    branch = complex(zeros(1,N));
    branch(delay_i+(1:shaped_samples)) = shaped_i;
    branch(delay_q+(1:shaped_samples)) = ...
        branch(delay_q+(1:shaped_samples))+1j*shaped_q;
    % Shift to k*Rs (k = -1, 0, +1) and add the subcarriers.
    waveform = waveform+branch.*exp(1j*2*pi*k*m/L);
end
reference = struct('i_rails',i_rails,'q_rails',q_rails);
end

function h = transmitter_rrc_pulse(beta,span,L)
% Unit-energy RRC; the removable singularities at t = 0 and |t| = T/(4*beta)
% take their limit values.
t = (-span/2:1/L:span/2);
h = zeros(size(t));
for k = 1:numel(t)
    x = t(k);
    if abs(x)<1e-12
        h(k) = 1+beta*(4/pi-1);
    elseif beta>0 && abs(abs(x)-1/(4*beta))<1e-12
        h(k) = beta/sqrt(2)*((1+2/pi)*sin(pi/(4*beta)) ...
            +(1-2/pi)*cos(pi/(4*beta)));
    else
        h(k) = (sin(pi*x*(1-beta))+4*beta*x*cos(pi*x*(1+beta))) ...
            /(pi*x*(1-(4*beta*x)^2));
    end
end
h = h/sqrt(sum(h.^2));
end
