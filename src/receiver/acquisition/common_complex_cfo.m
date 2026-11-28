function f = common_complex_cfo(acquisition,cfg)
%COMMON_COMPLEX_CFO One CFO for both polarizations from their preamble phasors,
% each polarization keeping its own complex amplitude.
% Grid over [-Rs/2, Rs/2) with about 8 points per 1/aperture, then fminbnd
% around the best point.
Rs = cfg.symbol_rate;
t = acquisition{1}.carrier_refinement.time_symbols;
aperture = max(t)-min(t);
grid = linspace(-Rs/2,Rs/2-eps(Rs/2),ceil(8*aperture)+1);
score = zeros(size(grid));
for k = 1:numel(grid)
    score(k) = objective(grid(k),acquisition,Rs);
end
[~,k] = max(score);
f = fminbnd(@(x)-objective(x,acquisition,Rs),grid(max(1,k-1)),grid(min(numel(grid),k+1)), ...
    optimset('TolX',1,'Display','off'));
end

function q = objective(f,acquisition,Rs)
% Sum over X and Y of the normalized periodogram of each polarization at frequency F.
q = 0;
for b = 1:2
    refinement = acquisition{b}.carrier_refinement;
    p = refinement.known_phasor;
    t = refinement.time_symbols;
    dt = t-mean(t);
    v = sum(p.*exp(-1j*2*pi*(f-acquisition{b}.rough_cfo_hz)/Rs*dt));
    q = q+abs(v)^2/(numel(p)*sum(abs(p).^2));
end
end
