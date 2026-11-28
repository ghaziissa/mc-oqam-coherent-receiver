function test_polarization_estimators()
%TEST_POLARIZATION_ESTIMATORS Noise-free Jones recovery of the static methods.
% Residual ||W*J - D||_F^2/2 after removing per-row phases (and the X/Y swap
% for the blind estimator); J is used only for scoring.
cfg = default_configuration(8101);
tx = generate_dualpol_mc_oqam(cfg);
P = cfg.preamble_symbols;
% Known preamble headers built as the simulator does (edge_preamble_* keeps
% only the edge rows).
for b = ["x","y"]
    r = tx.("reference_"+b);
    known_preamble.(b) = struct('edge_preamble_i',[r.i_rails(1,1:P);zeros(1,P);r.i_rails(3,1:P)], ...
        'edge_preamble_q',[r.q_rails(1,1:P);zeros(1,P);r.q_rails(3,1:P)], ...
        'preamble_i',r.i_rails(:,1:P),'preamble_q',r.q_rails(:,1:P));
end
receiver_settings = struct('symbol_rate',cfg.symbol_rate, ...
    'samples_per_symbol',cfg.samples_per_symbol, ...
    'number_of_symbols',cfg.number_of_symbols,'subcarriers',cfg.subcarriers, ...
    'rrc_rolloff',cfg.rrc_rolloff,'rrc_span_symbols',cfg.rrc_span_symbols,'preamble_symbols',P);
preamble_cfg = cfg.polarization_compensation.preamble;
preamble_cfg.cfo_search_range_hz = [0 0]; preamble_cfg.timing_search_range_T = [0 0];
% Noise-free cases: identity, X/Y swap, a diagonal phase matrix and 20 random
% unitary matrices.
stream = RandStream('mt19937ar','Seed',91817);
matrices = [{eye(2),[0 1;1 0],diag(exp(1j*[.7 -1.1]))}, ...
    arrayfun(@(~)random_unitary(stream),1:20,'UniformOutput',false)];
for k = 1:numel(matrices)
    J = matrices{k}; received = J*tx.waveform_xy;
    [W,diagnostics] = estimate_jones_from_preamble(received,receiver_settings, ...
        known_preamble,preamble_cfg);
    assert(diagnostics.completed && residual(W*J) < 1e-20,'polarization:PreambleRecovery', ...
        'Preamble estimator failed on case %d.',k);
    [W,diagnostics] = estimate_blind_stokes(received,receiver_settings, ...
        cfg.polarization_compensation.blind_stokes);
    assert(diagnostics.completed && norm(W'*W-eye(2),'fro') < 1e-12 ...
        && min(residual(W*J),residual([0 1;1 0]*W*J)) < 5e-3, ...
        'polarization:StokesRecovery','Blind Stokes estimator failed on case %d.',k);
end
% Identical X and Y inputs carry no separation axis.
[W,diagnostics] = estimate_blind_stokes(tx.waveform_xy([1 1],:),receiver_settings, ...
    cfg.polarization_compensation.blind_stokes);
assert(isempty(W) && diagnostics.termination_identifier=="polarization:BlindStokesEigenvalueGapInsufficient", ...
    'polarization:StokesDegenerateInput','Degenerate input must be rejected.');

% A constant separated branch has zero centered energy, not valid correlation.
r = [ones(1,8256);repmat([1 1j -1 -1j],1,2064)];
[W,diagnostics] = estimate_blind_stokes(r,receiver_settings, ...
    cfg.polarization_compensation.blind_stokes);
assert(isempty(W) && ~diagnostics.completed && isinf(diagnostics.output_cross_correlation) ...
    && diagnostics.termination_identifier=="polarization:BlindStokesOutputsCorrelated");

% Custom windows must respect the entire interpolation support, not just centers.
for window = {[480 511],[128 128.5],[130 129],[128 NaN]}
    o = preamble_cfg; o.clean_window_samples_zero_based = window{1};
    identifier = "polarization:InvalidCleanTrainingWindow";
    if isequal(window{1},[480 511]), identifier = "polarization:TrainingWindowTouchesUnknownPayload"; end
    assert_throws(@()estimate_jones_from_preamble(tx.waveform_xy,receiver_settings, ...
        known_preamble,o),identifier);
end
o = preamble_cfg; o.clean_window_samples_zero_based = [128 400];
[W,diagnostics] = estimate_jones_from_preamble(tx.waveform_xy,receiver_settings,known_preamble,o);
assert(diagnostics.completed && residual(W)<1e-20,'polarization:ValidCustomWindow');
end

function assert_throws(action,identifier)
% Passes only if ACTION throws an error with exactly IDENTIFIER.
try
    action();
catch exception
    assert(string(exception.identifier)==identifier,'polarization:UnexpectedRejection', ...
        'Expected %s, received %s: %s',identifier,exception.identifier,exception.message); return
end
error('polarization:ExpectedRejection','Expected %s.',identifier);
end

function value = residual(B)
% Truth-based Jones residual ||B - D||_F^2/2 with the per-row phases D removed.
value = norm(B-diag(exp(1j*angle(diag(B)))),'fro')^2/2;
end

function U = random_unitary(stream)
% Random unitary matrix: QR of a complex Gaussian matrix, diagonal phases removed.
[Q,R] = qr(randn(stream,2)+1j*randn(stream,2));
U = Q*diag(diag(R)./abs(diag(R)));
end
