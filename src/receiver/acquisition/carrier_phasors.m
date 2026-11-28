function phasor = carrier_phasors(obs,preamble,symbols)
%CARRIER_PHASORS Preamble-stripped edge strobes, interleaved Q,I in time order.
% Multiplying each strobe by its known sign (and -j for Q) removes the preamble
% modulation, so all phasors share the carrier phase. The two edges are summed.
% On the edges Q is sampled at m and I at m + 1/2, hence the Q,I order.
zi=sum(preamble.edge_preamble_i([1 3],symbols+1).*obs.YI([1 3],:),1);
zq=sum(-1j*preamble.edge_preamble_q([1 3],symbols+1).*obs.YQ([1 3],:),1);
phasor=complex(zeros(1,2*numel(symbols)));
phasor(1:2:end)=zq; phasor(2:2:end)=zi;
end
