function [tau,frequency] = joint_preamble_profile(rx,cfg,known_preamble,rough_cfo)
%JOINT_PREAMBLE_PROFILE Common timing and CFO of X and Y from the edge preambles.
% For each timing on a 1/32-T grid, the complex-amplitude profile over CFO is
% summed across both polarizations; the best timing is then refined with
% fminbnd. Strobe times (symbols): Q at m + 16 and I at m + 16.5 on the edges
% (the receive matched filter adds 16 T).
Rs = cfg.symbol_rate;
L = cfg.samples_per_symbol;
symbols = 4:cfg.preamble_symbols-5;
base_time = reshape([symbols+16;symbols+16+.5],1,[]);
dt = base_time-mean(base_time);
N = numel(dt);
aperture = max(dt)-min(dt);
grid = linspace(-Rs/2,Rs/2-eps(Rs/2),ceil(8*aperture)+1);
streams = cell(1,2);
steering = cell(1,2);
n = 0:size(rx,2)-1;
names = {'x','y'};
% Per polarization: remove the rough CFO, interpolate, and precompute the
% steering matrix of the frequency grid.
for b = 1:2
    streams{b} = upsample_by_two(rx(b,:).*exp(-1j*2*pi*rough_cfo(b)*n/(Rs*L)), ...
        design_causal_interpolator());
    steering{b} = exp(-1j*2*pi/Rs*(grid(:)-rough_cfo(b))*dt);
end

% Timing scan on [-1/2, 1/2) in 1/32-T steps.
taus = -.5:1/32:.5-1/32;
peak = zeros(size(taus));
peak_frequency = peak;
for k = 1:numel(taus)
    [peak(k),peak_frequency(k)] = evaluate(taus(k));
end
% Bounded refinement between the neighbours of the best grid timing.
[~,k] = max(peak);
tau_low = taus(max(1,k-1));
tau_high = min(.5-eps(.5),taus(min(numel(taus),k+1)));
if k == numel(taus), tau_high = .5-eps(.5); end
if tau_high > tau_low
    tau = fminbnd(@(x)-evaluate(x),tau_low,tau_high,optimset('TolX',sqrt(eps),'Display','off'));
else
    tau = taus(k);
end
[score,frequency] = evaluate(tau);
% Keep the scanned grid point if the bounded refinement is worse.
if peak(k) > score
    tau = taus(k);
    frequency = peak_frequency(k);
end

    function [best_score,best_frequency] = evaluate(t)
    % Score of timing T: summed normalized periodograms of the X and Y preamble
    % phasors, maximized over frequency (grid, then fminbnd).
        phasors = cell(1,2);
        energy = zeros(1,2);
        curve = zeros(size(grid));
        for branch = 1:2
            p = carrier_phasors(extract_rails(streams{branch},cfg,t,symbols), ...
                known_preamble.(names{branch}),symbols);
            phasors{branch} = p;
            energy(branch) = N*sum(abs(p).^2);
            curve = curve+(abs(steering{branch}*p(:)).^2/energy(branch)).';
        end
        [best_score,j] = max(curve);
        low_frequency = grid(max(1,j-1));
        high_frequency = grid(min(numel(grid),j+1));
        best_frequency = fminbnd(@(freq)-frequency_score(freq),low_frequency,high_frequency, ...
            optimset('TolX',1,'Display','off'));
        refined_score = frequency_score(best_frequency);
        if refined_score < best_score
            best_frequency = grid(j);
        else
            best_score = refined_score;
        end

        function v = frequency_score(freq)
            v = 0;
            for branch2 = 1:2
                v = v+abs(sum(phasors{branch2}.*exp(-1j*2*pi*(freq-rough_cfo(branch2))*dt/Rs)))^2 ...
                    /energy(branch2);
            end
        end
    end
end
