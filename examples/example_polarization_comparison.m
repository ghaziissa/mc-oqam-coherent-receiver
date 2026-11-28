function summary = example_polarization_comparison(snr_db,seed)
%EXAMPLE_POLARIZATION_COMPARISON Oracle, preamble, blind Stokes and sliding
% window tracking.
% Same frame and random static Jones matrix for every method; the same
% receiver follows each polarization stage. InverseResidual is the truth-based
% Jones error ||W*J - D||^2/2 of the static methods (NaN for sliding window
% tracking).
if nargin < 1, snr_db = [8 10 12]; end
if nargin < 2, seed = 3800000001; end
setup_receiver();
% One random unitary Jones matrix (QR of a complex Gaussian matrix with the
% diagonal phases removed), shared by every method and SNR.
rs = RandStream('mt19937ar','Seed',seed+700000);
[Q,R] = qr(randn(rs,2)+1j*randn(rs,2)); J = Q*diag(diag(R)./abs(diag(R)));
methods = ["oracle","preamble","blind_stokes","sliding_window_tracking"];
rows = cell(0,5);
% Same declared seed for every run: all methods see the same data and noise.
for snr = snr_db
    for method = methods
        cfg = default_configuration(seed);
        cfg.jones_matrix = J; cfg.electrical_snr_db = snr;
        cfg.polarization_compensation.mode = method;
        out = simulate_and_receive(cfg);
        ber = NaN; residual = NaN;
        if out.completion.completed, ber = out.ber.pooled_by_cpr.mbps; end
        if isfield(out.polarization,'inverse_residual')
            residual = out.polarization.inverse_residual;
        end
        rows(end+1,:) = {snr,method,out.completion.completed,ber,residual}; %#ok<AGROW>
    end
end
% Table: M-BPS BER and, for the static methods, the Jones inverse residual.
summary = cell2table(rows,'VariableNames', ...
    {'ElectricalSNR_dB','Method','Completed','MBPS_BER','InverseResidual'});
disp(summary);
end
