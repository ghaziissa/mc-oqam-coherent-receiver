function test_blocks()
%TEST_BLOCKS Physical channel blocks behave as modelled.
cfg = default_configuration(9101);

% Tx and LO Wiener phases: common to X/Y, expected variance, independent.
N = 400000; probe = ones(2,N);
[tx_pn,tx_phase] = apply_tx_laser_phase_noise(probe,cfg);
cfg.cfo_hz = 0; cfg.cpo_rad = 0;
[lo_pn,lo] = apply_rx_lo_carrier_impairments(probe,0:N-1,N,0,cfg);
dt = 1/(cfg.symbol_rate*cfg.samples_per_symbol);
tx_increments = diff(tx_phase); lo_increments = diff(lo.lo_phase_rad);
correlation = corrcoef(tx_increments,lo_increments);
assert(isequal(tx_pn(1,:),tx_pn(2,:)) && isequal(lo_pn(1,:),lo_pn(2,:)), ...
    'blocks:PhaseNotCommon','Laser phase noise must be common to X and Y.');
assert(abs(var(tx_increments,1)/(2*pi*cfg.tx_linewidth_hz*dt)-1) < .01 ...
    && abs(var(lo_increments,1)/(2*pi*cfg.lo_linewidth_hz*dt)-1) < .01 ...
    && abs(correlation(1,2)) < .01,'blocks:PhaseNoiseStatistics', ...
    'Tx/LO phase increments must have the Wiener variance and be independent.');

% Forward CD followed by the known CDE is an identity.
tx = generate_dualpol_mc_oqam(cfg);
p = struct('Rs',cfg.symbol_rate,'f0',299792458/cfg.wavelength_m, ...
    'CD',cfg.dispersion_ps_nm_km*100*1e-3);
[with_cd,guard] = apply_chromatic_dispersion(tx.waveform_xy,p, ...
    cfg.samples_per_symbol,cd_padding_requirements(p,cfg.samples_per_symbol));
recovered = apply_known_cde_dualpol(with_cd,p,cfg.samples_per_symbol,guard,true);
assert(norm(recovered-tx.waveform_xy,'fro')^2/norm(tx.waveform_xy,'fro')^2 < 1e-24, ...
    'blocks:CDCDEIdentity','CD followed by CDE must reproduce the transmitted frame.');

% One sampling clock for both polarizations.
t = cfg; t.timing_offset_symbols = .3; t.clock_offset_ppm = 20;
x = repmat(tx.waveform_xy(1,:),2,1);
timed = apply_common_timing_sco_dualpol(x,0:size(x,2)-1,0,t);
assert(max(abs(timed(1,:)-timed(2,:))) < 1e-14,'blocks:TimingNotCommon', ...
    'Timing offset and SCO must be identical on X and Y.');

% Independent X/Y AWGN at the configured SNR.
n = cfg; n.electrical_snr_db = 10;
[~,noise] = add_independent_dualpol_awgn(ones(2,100000),1:100000,n);
s = noise.samples_xy; covariance = s*s'/size(s,2);
assert(abs(covariance(1,2))/sqrt(real(covariance(1,1)*covariance(2,2))) < .03 ...
    && abs(mean(diag(covariance))/noise.standard_deviation^2-1) < .02, ...
    'blocks:AWGN','X/Y noise must be independent with the configured variance.');

% The CFO-CD delay correction is exactly neutral for zero CD or zero CFO.
receiver_settings = struct('symbol_rate',cfg.symbol_rate,'samples_per_symbol',cfg.samples_per_symbol, ...
    'known_accumulated_cd_s_per_m',0,'known_optical_carrier_hz',p.f0);
x = tx.waveform_xy(:,1:4096);
zero_cd = correct_cfo_cd_delay(x,receiver_settings,80e6,true);
receiver_settings.known_accumulated_cd_s_per_m = p.CD;
zero_cfo = correct_cfo_cd_delay(x,receiver_settings,0,true);
assert(isequal(zero_cd,x) && isequal(zero_cfo,x),'blocks:CFOCDNotNeutral', ...
    'The CFO-CD correction must bypass for zero CD or zero CFO.');
end
