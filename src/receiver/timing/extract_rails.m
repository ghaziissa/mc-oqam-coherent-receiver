function x = extract_rails(stream,cfg,tau_symbols,symbol_indices)
%EXTRACT_RAILS Rail strobes of three subcarriers at timing TAU_SYMBOLS.
% Farrow read -> per-subcarrier down-conversion -> RRC matched filter ->
% I/Q strobes. The filtered branches are kept for phase search and the TED.
% INPUTS
%   stream         : 8-SPS interpolated stream (upsample_by_two)
%   cfg            : receiver configuration (L, RRC, subcarriers [-1 0 1])
%   tau_symbols    : timing correction eta_q in symbols (positive reads later)
%   symbol_indices : contiguous zero-based symbols m of one timing block
% OUTPUTS (x)
%   YI, YQ            : 3 x count complex rails, one sample per symbol per rail
%   branches          : 4-SPS matched-filter outputs (TED midpoints, phase search)
%   index_i, index_q  : positions of the I/Q strobes inside each branch
%   latest_raw_sample : last 4-SPS input sample used (feedback scheduling)

% L samples/symbol (4). The Tx and Rx RRC filters both have numel(h) taps,
% so their combined full-convolution delay is numel(h)-1 = 128 samples (32 T).
L = cfg.samples_per_symbol;
h = rrc_pulse(cfg.rrc_rolloff,cfg.rrc_span_symbols,L);
filter_chain_delay = numel(h)-1;
first = symbol_indices(1);
count = numel(symbol_indices);

%% 1. Timing-corrected 4-SPS samples (cubic Lagrange read at tau_symbols)
% Zero-based 4-SPS grid. It starts one symbol early, so the TED's previous
% endpoint of the first symbol exists, and it extends past the last strobe
% plus the matched-filter support.
grid = (first-1)*L:(first+count)*L+filter_chain_delay+L-1;
[corrected,latest] = farrow_interpolator(stream,grid,tau_symbols,L);
% branches{.}(j) corresponds to full-convolution index offset+j-1 (see step 3).
offset = grid(1)+filter_chain_delay;
YI = complex(zeros(3,count));
YQ = complex(zeros(3,count));
branches = cell(1,3);
index_i = cell(1,3);
index_q = cell(1,3);

for position=1:3
    % Subcarrier k = cfg.subcarriers(position), i.e. -1, 0, +1.
    k = cfg.subcarriers(position);
    %% 2. Down-convert subcarrier k and matched-filter it (still 4 SPS)
    % The mixer phase uses the absolute grid index, so it stays continuous
    % across timing blocks.
    branches{position} = conv(corrected.*exp(-1j*2*pi*k*grid/L),h,'valid');
    %% 3. Rail strobes: decimate 4 SPS -> 1 sample/T per rail
    % Parity alpha_k: centre (k=0) has I at mT and Q at mT+T/2; the edges
    % (k=+-1) are reversed. Strobe index v = m*L + D + alpha_k*L/2 for I and
    % m*L + D + (1-alpha_k)*L/2 for Q (thesis Eq. A.6), shifted
    % to the position inside the 'valid' output; +1 converts to one-based.
    alpha = double(mod(k,2)~=0);
    index_i{position} = symbol_indices*L+filter_chain_delay+alpha*L/2-offset+1;
    index_q{position} = symbol_indices*L+filter_chain_delay+(1-alpha)*L/2-offset+1;
    YI(position,:) = branches{position}(index_i{position});
    YQ(position,:) = branches{position}(index_q{position});
end
x = struct('YI',YI,'YQ',YQ,'branches',{branches},'index_i',{index_i}, ...
    'index_q',{index_q},'latest_raw_sample',latest);
end
