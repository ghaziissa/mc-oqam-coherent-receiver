function [cfo,coherence] = preamble_lag_cfo(rx,cfg,preamble)
%PREAMBLE_LAG_CFO Coarse CFO of one polarization from the known edge preambles.
% Lag-one products of preamble-stripped I and Q strobes (symbols 8..P-9);
% COHERENCE = |sum|/sum|.| also scores the X/Y order (resolve_xy_order).
% The lag-one phase is 2*pi*CFO*T, so the estimate is unambiguous within +-Rs/2.
L = cfg.samples_per_symbol;
h = rrc_pulse(cfg.rrc_rolloff,cfg.rrc_span_symbols,L);
symbols = 8:cfg.preamble_symbols-9;
delay = numel(h)-1;
m = 0:numel(rx)-1;
total = 0;
magnitude = 0;
% Per edge: down-convert, matched-filter, take the I (+T/2) and Q strobes and
% remove the known preamble signs.
for position = [1 3]
    k = cfg.subcarriers(position);
    branch = conv(rx.*exp(-1j*2*pi*k*m/L),h);
    base = symbols*L+delay;
    zi = preamble.edge_preamble_i(position,symbols+1).*branch(base+L/2+1);
    zq = -1j*preamble.edge_preamble_q(position,symbols+1).*branch(base+1);
    products = [zi(2:end).*conj(zi(1:end-1)),zq(2:end).*conj(zq(1:end-1))];
    total = total+sum(products);
    magnitude = magnitude+sum(abs(products));
end
cfo = cfg.symbol_rate*angle(total)/(2*pi);
coherence = abs(total)/max(magnitude,eps);
end
