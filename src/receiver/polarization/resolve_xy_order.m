function P = resolve_xy_order(y,receiver_settings,known_preamble)
%RESOLVE_XY_ORDER Choose identity or X/Y swap for a blind demultiplexer output,
% from the edge-preamble lag-CFO coherence of each labelling (thesis Sec. 4.4).
% Score of a labelling = sum of the log coherences of its X and Y preambles.
permutations = {eye(2),[0 1;1 0]};
scores = zeros(1,2);
for k = 1:2
    candidate = permutations{k}*y;
    [~,coherence_x] = preamble_lag_cfo(candidate(1,:),receiver_settings,known_preamble.x);
    [~,coherence_y] = preamble_lag_cfo(candidate(2,:),receiver_settings,known_preamble.y);
    scores(k) = sum(log(max([coherence_x coherence_y],realmin)));
end
[~,selected] = max(scores);
P = permutations{selected};
end
