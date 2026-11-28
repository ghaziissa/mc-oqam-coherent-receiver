function out = simulate_and_receive(cfg)
%SIMULATE_AND_RECEIVE Simulate one dual-polarization frame and receive it.
%   Tx -> Tx laser PN -> CD -> Jones J(t) -> LO PN + CFO/CPO -> timing/SCO ->
%   AWGN -> known CDE -> polarization compensation -> receiver -> BER.
% cfg.polarization_compensation.mode selects "sliding_window_tracking" (final
% receiver) or a static comparison method: "oracle" (true J^H), "preamble"
% (static Jones matrix fitted to the known preamble) or "blind_stokes"
% (closed-form blind Stokes CMA). The same receiver follows in every case.
%
% Main OUTPUT fields: stages (every intermediate waveform), receiver,
% fallbacks, completion, ber, error_counts, cpr_results, cfo and timing.
% TRUTH holds the simulated impairments and payload; it is used only for
% scoring.

%% 0. Run from this folder with only this package on the path (restored on exit)
previous_directory = pwd;
previous_path = path;
restore = onCleanup(@()restore_environment(previous_directory,previous_path));
cd(fileparts(mfilename('fullpath')));
setup_receiver();
if nargin < 1 || isempty(cfg)
    cfg = default_configuration();
end

%% 1. Configuration checks (the Jones bypass is meaningful only for the oracle)
Fs = cfg.symbol_rate*cfg.samples_per_symbol;
mode = string(cfg.polarization_compensation.mode);
if ~isfield(cfg,'enable_jones_compensation'), cfg.enable_jones_compensation = true; end
validateattributes(cfg.enable_jones_compensation,{'logical','numeric'},{'scalar','real','finite'});
assert(any(cfg.enable_jones_compensation == [0 1]),'receiver:InvalidJonesCompensationFlag', ...
    'enable_jones_compensation must be true or false.');
assert(mode == "oracle" || logical(cfg.enable_jones_compensation), ...
    'receiver:ConflictingPolarizationEnableFlags', ...
    'The Jones-compensation bypass is supported only in oracle mode.');

%% 2. Transmitter and channel, in physical order
% Tx laser phase noise acts before CD; the LO phase noise, CFO and CPO act
% after the polarization rotation, as in the link.
tx = generate_dualpol_mc_oqam(cfg);
N = size(tx.waveform_xy,2);
[tx_after_laser,tx_phase] = apply_tx_laser_phase_noise(tx.waveform_xy,cfg);

% CD: zero guards (PADDING samples per side) keep the FFT-based CD and CDE
% from wrapping around. RELATIVE_INDEX is the sample index relative to the
% start of the original frame, shared by every later channel stage.
accumulated_cd_s_per_m = cfg.dispersion_ps_nm_km*cfg.fiber_length_km*1e-3;
cd_parameters = struct('Rs',cfg.symbol_rate,'f0',299792458/cfg.wavelength_m, ...
    'CD',double(cfg.enable_cd)*accumulated_cd_s_per_m);
if cfg.enable_cd
    padding = cd_padding_requirements(cd_parameters,cfg.samples_per_symbol);
    [after_cd,cd_guard] = apply_chromatic_dispersion( ...
        tx_after_laser,cd_parameters,cfg.samples_per_symbol,padding);
else
    padding = 0;
    after_cd = tx_after_laser;
    cd_guard = struct('padding_samples_per_side',0,'padded_length_samples',N, ...
        'original_indices',1:N);
end
relative_index = -padding:N+padding-1;

% Polarization rotation J(t), common LO/carrier impairments, common timing
% offset and SCO, independent AWGN per polarization, then the receiver's
% known-CD equalization (CDE), which also crops the guards.
J = jones_trajectory(relative_index/Fs,cfg.jones_matrix,cfg.motion);
after_jones = reshape(pagemtimes(J,reshape(after_cd,2,1,[])),2,[]);
[after_carrier,lo_truth] = apply_rx_lo_carrier_impairments( ...
    after_jones,relative_index,N,padding,cfg);
after_timing = apply_common_timing_sco_dualpol(after_carrier,relative_index,padding,cfg);
[after_awgn,noise] = add_independent_dualpol_awgn(after_timing,cd_guard.original_indices,cfg);
after_cde = apply_known_cde_dualpol(after_awgn,cd_parameters,cfg.samples_per_symbol, ...
    cd_guard,logical(cfg.enable_cd_compensation));

%% 3. Receiver inputs
% Receiver inputs: known edge-preamble headers and public metadata only.
% TRUTH below is kept for scoring only; it is never passed to the receiver.
truth = struct('transmitted_i_x',tx.reference_x.i_rails,'transmitted_q_x',tx.reference_x.q_rails, ...
    'transmitted_i_y',tx.reference_y.i_rails,'transmitted_q_y',tx.reference_y.q_rails, ...
    'injected_true_cfo_hz',cfg.cfo_hz,'injected_clock_offset_ppm',cfg.clock_offset_ppm, ...
    'injected_static_timing_offset_T',cfg.timing_offset_symbols, ...
    'accumulated_cd_s_per_m',cd_parameters.CD,'optical_carrier_hz',cd_parameters.f0, ...
    'symbol_rate_hz',cfg.symbol_rate,'tx_phase_rad',tx_phase,'lo_carrier',lo_truth);
% Known preamble, two views: preamble_i/q (all subcarriers) and
% edge_preamble_i/q (edge rows only, centre left at zero) for the edge-only
% acquisition and timing stages.
P = cfg.preamble_symbols;
for b = ["x","y"]
    reference = tx.("reference_"+b);
    header = struct('edge_preamble_i',zeros(3,P),'edge_preamble_q',zeros(3,P), ...
        'preamble_i',reference.i_rails(:,1:P),'preamble_q',reference.q_rails(:,1:P));
    header.edge_preamble_i([1 3],:) = reference.i_rails([1 3],1:P);
    header.edge_preamble_q([1 3],:) = reference.q_rails([1 3],1:P);
    known_preamble.(b) = header;
end
% Receiver metadata: rates, frame geometry and the known CD (for the CFO-CD
% delay correction).
receiver_settings = struct( ...
    'symbol_rate',cfg.symbol_rate,'samples_per_symbol',cfg.samples_per_symbol, ...
    'number_of_symbols',cfg.number_of_symbols,'subcarriers',cfg.subcarriers, ...
    'rrc_rolloff',cfg.rrc_rolloff,'rrc_span_symbols',cfg.rrc_span_symbols, ...
    'preamble_symbols',P, ...
    'known_accumulated_cd_s_per_m',double(cfg.enable_cd_compensation)*cd_parameters.CD, ...
    'known_optical_carrier_hz',cd_parameters.f0);
% The CFO-CD delay correction applies only when CD is present and compensated.
correction_settings = struct('enable_cfo_cd_delay',logical(cfg.cfo_cd_correction.enable) ...
    && logical(cfg.enable_cd) && logical(cfg.enable_cd_compensation));
% CONTEXT bundles everything the receiver may know. CDE_FILTER describes the
% known CD-compensation filter and crop, which shape the noise profile used
% by the polarization tracking.
context = struct('receiver_settings',receiver_settings,'known_preamble',known_preamble, ...
    'correction_settings',correction_settings, ...
    'cde_filter',struct('enabled',logical(cfg.enable_cd_compensation), ...
    'input_length',cd_guard.padded_length_samples, ...
    'output_indices',cd_guard.original_indices, ...
    'samples_per_symbol',cfg.samples_per_symbol,'parameters',cd_parameters));

%% 4. Polarization compensation, then the same receiver for every mode
% "sliding_window_tracking": polarization tracking inside
% receive_samples (final receiver). Other modes: a static one-tap
% estimate, then receive_frame.
receiver_output = struct(); fallbacks = struct(); receiver_input_xy = [];
polarization = struct('mode',mode,'completed',false);
if ~cfg.run_receiver
    receiver = incomplete("receiver:ReceiverDisabled","Receiver execution disabled by configuration.");
elseif mode == "sliding_window_tracking"
    [receiver_output,fallbacks] = receive_samples(after_cde,context);
    receiver = receiver_output.receiver;
    receiver_input_xy = receiver_output.waveform;
    polarization = receiver_output.polarization;
    polarization.mode = mode;
else
    [receiver_input_xy,polarization] = static_polarization( ...
        after_cde,receiver_settings,known_preamble,cfg);
    if polarization.completed
        [receiver,fallbacks] = receive_frame( ...
            receiver_input_xy,receiver_settings,known_preamble,correction_settings);
    else
        receiver = incomplete("receiver:PolarizationAcquisitionFailed", ...
            polarization.termination_identifier+": "+polarization.termination_message);
    end
end

%% 5. Collect stages, diagnostics and the BER / timing scores
out = struct('configuration',cfg,'sample_rate_hz',Fs,'truth',truth);
out.stages = struct('transmitter',tx,'tx_after_laser_xy',tx_after_laser, ...
    'after_cd_xy',after_cd,'after_jones_xy',after_jones, ...
    'after_carrier_xy',after_carrier,'after_timing_xy',after_timing, ...
    'after_awgn_xy',after_awgn,'after_cde_xy',after_cde, ...
    'receiver_input_xy',receiver_input_xy);
out.diagnostics = struct('cd_parameters',cd_parameters,'cd_guard',cd_guard, ...
    'noise',noise,'relative_sample_index',relative_index);
out.polarization = polarization;
out.context = context;
out.receiver_output = receiver_output;
out.fallbacks = fallbacks;
out.receiver = receiver;
out = attach_receiver_summary(out,cfg);
if cfg.verbose
    print_summary(out);
end
end

function [receiver_input_xy,polarization] = static_polarization( ...
    after_cde,receiver_settings,known_preamble,cfg)
% Static one-tap comparison methods. INVERSE_RESIDUAL is the truth-based
% ||W*J - D||_F^2/2 after removing per-row phases D (0 for a perfect inverse).
mode = string(cfg.polarization_compensation.mode);
switch mode
    case "oracle"
        if cfg.enable_jones_compensation
            W = cfg.jones_matrix';
            receiver_input_xy = W*after_cde;
            identifier = "polarization:OracleComplete";
        else
            W = eye(2);
            receiver_input_xy = after_cde;
            identifier = "polarization:OracleBypassed";
        end
        polarization = struct('mode',mode,'completed',true, ...
            'termination_identifier',identifier,'termination_message',"");
    case "preamble"
        [W,polarization] = estimate_jones_from_preamble( ...
            after_cde,receiver_settings,known_preamble,cfg.polarization_compensation.preamble);
    case "blind_stokes"
        [W,polarization] = estimate_blind_stokes( ...
            after_cde,receiver_settings,cfg.polarization_compensation.blind_stokes);
        if polarization.completed
            W = resolve_xy_order(W*after_cde,receiver_settings,known_preamble)*W;
        end
    otherwise
        error('receiver:UnsupportedPolarizationMode', ...
            'Polarization mode must be sliding_window_tracking, oracle, preamble or blind_stokes.');
end

% The truth-based residual is a diagnostic only; it does not affect reception.
polarization.equalizer_matrix = W;
polarization.inverse_residual = NaN;
if ~polarization.completed
    receiver_input_xy = [];
    return
end
if mode ~= "oracle"
    receiver_input_xy = W*after_cde;
end
B = W*cfg.jones_matrix;
polarization.inverse_residual = norm(B-diag(exp(1j*angle(diag(B)))),'fro')^2/2;
end

function restore_environment(directory,search_path)
cd(directory);
path(search_path);
end

function receiver = incomplete(identifier,message)
% Failure record with the same status fields as a completed receiver.
receiver = struct('completed',false,'termination_identifier',string(identifier), ...
    'termination_message',string(message));
end

function out = attach_receiver_summary(out,cfg)
% Scores the M-BPS output and copies the CFO and timing diagnostics into the
% top-level output.
receiver = out.receiver;
out.completion = struct('completed',logical(receiver.completed), ...
    'termination_identifier',string(receiver.termination_identifier), ...
    'termination_message',string(receiver.termination_message));
out.cpr_results = struct(); out.error_counts = struct();
out.ber = struct('selected',NaN,'pooled_by_cpr',struct(),'evaluated_bits_by_cpr',struct());
out.cfo = struct(); out.cfo_cd_correction = struct(); out.timing = struct();
if ~receiver.completed, return; end
metrics = score_receiver_output(receiver,out.truth);
acquisition_cfo = [receiver.acquisition_xy{1}.total_cfo_hz,receiver.acquisition_xy{2}.total_cfo_hz];
out.cfo = struct('coarse_common_hz',receiver.coarse_cfo_hz, ...
    'acquisition_total_hz_xy',acquisition_cfo,'acquisition_error_hz_xy',acquisition_cfo-cfg.cfo_hz);
out.cfo_cd_correction = receiver.cfo_cd_delay_correction;
out.timing = struct('calibration',receiver.calibration, ...
    'handover_symbol',receiver.handover_symbol,'tracking',receiver.timing, ...
    'rms_corrected_truth_T',metrics.timing_rms_T, ...
    'maximum_error_corrected_truth_T',metrics.timing_max_abs_T);
x = metrics.x.mbps;
y = metrics.y.mbps;
errors = x.bit_errors+y.bit_errors;
bits = x.total_bits+y.total_bits;
out.cpr_results.mbps = struct('x',x,'y',y,'pooled_bit_errors',errors, ...
    'pooled_evaluated_bits',bits,'pooled_ber',errors/bits);
out.error_counts.mbps = struct('x',x.bit_errors, ...
    'y',y.bit_errors,'pooled',errors,'evaluated_bits_x',x.total_bits, ...
    'evaluated_bits_y',y.total_bits,'evaluated_bits_pooled',bits);
out.ber.pooled_by_cpr.mbps = errors/bits;
out.ber.evaluated_bits_by_cpr.mbps = bits;
out.ber.selected = out.ber.pooled_by_cpr.mbps;
end

function print_summary(out)
fprintf('\n=== MC-OQAM RECEIVER: ONE FRAME ===\n');
fprintf('Receiver completed : %d\n',out.completion.completed);
if out.completion.completed
    fprintf('M-BPS BER                 : %.6g\n',out.ber.pooled_by_cpr.mbps);
    fprintf('CFO-CD applied delay      : %.9g T\n', ...
        out.cfo_cd_correction.applied_physical_delay_T);
    fprintf('Timing RMS                : %.9g T\n', ...
        out.timing.rms_corrected_truth_T);
else
    fprintf('Termination: %s -- %s\n',out.completion.termination_identifier, ...
        out.completion.termination_message);
end
end
