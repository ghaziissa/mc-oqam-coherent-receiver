function obs = timing_observation(stream,cfg,tau,symbols,protect,long_phase_context)
%TIMING_OBSERVATION Rails of one block plus the phase-protected Gardner detector.
% PROTECT=false returns the rails only. LONG_PHASE_CONTEXT=false takes the
% detector's phase reference from the block's own symbols (first pass); true
% from the 128-symbol context around them (second timing pass). The detector
% output always uses the block itself.
% OUTPUT obs: YI, YQ (1 sample/T per rail), phase_rad, ted (edge-summed
% rail-separated Gardner output of this block, thesis Eq. 3.15) and
% latest_raw_sample.
x = extract_rails(stream,cfg,tau,symbols);
obs = struct('YI',x.YI,'YQ',x.YQ,'latest_raw_sample',x.latest_raw_sample, ...
    'phase_rad',NaN,'ted',NaN);
if ~protect, return; end

%% 1. Phase protection: phase reference for the detector only (thesis Eq. 3.18)
if long_phase_context
    context_rails = extract_rails(stream,cfg,tau,phase_context_symbols(cfg,symbols));
    obs.phase_rad = detector_phase_search(context_rails);
    obs.latest_raw_sample = max(x.latest_raw_sample,context_rails.latest_raw_sample);
else
    obs.phase_rad = detector_phase_search(x);
end

%% 2. Rail-separated Gardner detector on the edges, each rail on its own grid
% (thesis Eqs. 3.13-3.14): strobe ii, midpoint ii-L/2 (half a symbol earlier),
% previous strobe ii-L.
L = cfg.samples_per_symbol;
rotation = exp(-1j*obs.phase_rad);
ted_per_edge = zeros(1,2);
edge_positions = [1 3];
for edge = 1:2
    position = edge_positions(edge);
    branch = x.branches{position}*rotation;
    rail_i = real(branch);
    rail_q = imag(branch);
    ii = x.index_i{position};
    iq = x.index_q{position};
    e_i = rail_i(ii-L/2).*(rail_i(ii)-rail_i(ii-L));
    e_q = rail_q(iq-L/2).*(rail_q(iq)-rail_q(iq-L));
    ted_per_edge(edge) = mean(e_i+e_q);
end
obs.ted = sum(ted_per_edge);
end
