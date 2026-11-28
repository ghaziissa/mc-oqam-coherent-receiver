function mbps = joint_oqam_mbps(YI, YQ, known_preamble, symbol_indices, preamble_symbols)
%JOINT_OQAM_MBPS Joint-subcarrier OQAM modified blind phase search (B=64, L=15).
% For each hypothesis b*pi/B the rails are rotated, reconstructed as
% Re{YI}+j*Im{YQ} and sliced; the squared distance summed over the three
% subcarriers and a centred 15-symbol window picks the phase (Nguyen et al.,
% PTL 28(24) 2016; per-subcarrier metric from Tang et al., OE 23(5) 2015).
% The pi-periodic estimate is lifted with an EWMA increment predictor, and the
% remaining common pi ambiguity is resolved on the known edge preambles.
B = 64; L = 15; predictor_gain = 0.15;

%% 1. Squared distance to the nearest +-1 decisions for every phase hypothesis
[n_subcarriers, n_symbols] = size(YI);
phase_grid_rad = (1:B)*pi/B;
distance = zeros(n_subcarriers, B, n_symbols);
for hypothesis = 1:B
    rotation = exp(-1j*phase_grid_rad(hypothesis));
    reconstructed = real(YI*rotation) + 1j*imag(YQ*rotation);
    decisions = slice_binary(real(reconstructed)) + 1j*slice_binary(imag(reconstructed));
    distance(:, hypothesis, :) = reshape(abs(reconstructed - decisions).^2, ...
        n_subcarriers, 1, n_symbols);
end

%% 2. Average over the subcarriers and sum over a centred L-symbol window
left_context = floor((L - 1)/2);
right_context = L - 1 - left_context;
weights = ones(3, 1)/3;
instantaneous = zeros(B, n_symbols);
for sc = 1:n_subcarriers
    instantaneous = instantaneous + weights(sc)*reshape(distance(sc, :, :), B, n_symbols);
end
window_metric = centered_sliding_sum(instantaneous, left_context, right_context);

%% 3. Best hypothesis per symbol, lifted out of the pi ambiguity with an
%  EWMA-predicted phase increment (gain 0.15)
raw_phase_rad = zeros(1, n_symbols);
phase_core_rad = zeros(1, n_symbols);
predicted_increment = 0;
for symbol_index = 1:n_symbols
    [~, selected] = min(window_metric(:, symbol_index));
    raw_phase_rad(symbol_index) = phase_grid_rad(selected);
    if symbol_index == 1
        prediction = 0;
    else
        prediction = phase_core_rad(symbol_index - 1) + predicted_increment;
    end
    lifted = raw_phase_rad(symbol_index) + ...
        round((prediction - raw_phase_rad(symbol_index))/pi)*pi;
    phase_core_rad(symbol_index) = lifted;
    if symbol_index > 1
        measured_increment = lifted - phase_core_rad(symbol_index - 1);
        predicted_increment = (1 - predictor_gain)*predicted_increment + ...
            predictor_gain*measured_increment;
    end
end

% Common pi ambiguity: compare both branches against the known edge preambles.
preamble_columns = symbol_indices >= 0 & symbol_indices < preamble_symbols;
logical_indices = symbol_indices(preamble_columns)+1;
ambiguity_scores = zeros(1, 2);
for ambiguity_branch = 0:1
    correction = exp(-1j*(phase_core_rad(preamble_columns)+ambiguity_branch*pi));
    for edge = [1 3]
        corrected_i = real(YI(edge, preamble_columns).*correction);
        corrected_q = imag(YQ(edge, preamble_columns).*correction);
        ambiguity_scores(ambiguity_branch+1) = ambiguity_scores(ambiguity_branch+1) ...
            + sum((corrected_i-known_preamble.edge_preamble_i(edge, logical_indices)).^2) ...
            + sum((corrected_q-known_preamble.edge_preamble_q(edge, logical_indices)).^2);
    end
end
[~, selected] = min(ambiguity_scores);
phase_applied_rad = phase_core_rad + (selected-1)*pi;
common_correction = exp(-1j*phase_applied_rad);
mbps = struct('YI_corrected', YI.*common_correction, 'YQ_corrected', YQ.*common_correction, ...
    'raw_phase_rad', raw_phase_rad, 'phase_core_rad', phase_core_rad, ...
    'phase_applied_rad', phase_applied_rad, 'selected_ambiguity_branch', selected-1, ...
    'ambiguity_scores', ambiguity_scores);
end

function decisions = slice_binary(samples)
% Nearest of {-1,+1}; an exact tie goes to -1.
decisions = ones(size(samples));
decisions(abs(samples + 1) <= abs(samples - 1)) = -1;
end

function window_sum = centered_sliding_sum(values, left_context, right_context)
% Sum of VALUES over [n-left_context, n+right_context], shrinking at the ends.
[n_rows, n_symbols] = size(values);
cumulative = [zeros(n_rows, 1), cumsum(values, 2)];
window_sum = zeros(size(values));
for symbol_index = 1:n_symbols
    first = max(1, symbol_index - left_context);
    last = min(n_symbols, symbol_index + right_context);
    window_sum(:, symbol_index) = cumulative(:, last + 1) - cumulative(:, first);
end
end
