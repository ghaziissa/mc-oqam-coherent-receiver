function [f,origin] = complex_frequency_fit(p,t,Rs,rough_cfo_hz)
%COMPLEX_FREQUENCY_FIT Residual CFO maximizing |sum p.*exp(-j*2*pi*f*t/Rs)|^2.
% Grid search over the total-CFO range [-Rs/2,Rs/2) (shifted by the rough
% CFO), refined with fminbnd. There is no phase unwrapping, so it cannot slip
% by a full turn. ORIGIN is the carrier phase of the fitted line at t = 0.
tref = mean(t);
dt = t-tref;
aperture = max(t)-min(t);
df = Rs/(8*aperture);
total_upper = Rs/2-eps(Rs/2); % largest double below the open bound
total_grid = linspace(-Rs/2,total_upper,ceil(Rs/df)+1);
grid = total_grid-rough_cfo_hz;
z = exp(-1j*2*pi/Rs*grid(:)*dt)*p(:);
cost = abs(z).^2;
[~,k] = max(cost);
f_low = grid(max(1,k-1));
f_high = grid(min(numel(grid),k+1));
objective = @(x)-abs(sum(p.*exp(-1j*2*pi*x/Rs*dt))).^2;
f = fminbnd(objective,f_low,f_high,optimset('TolX',1,'Display','off'));
s = sum(p.*exp(-1j*2*pi*f/Rs*dt));
origin = angle(s)-2*pi*f/Rs*tref;
end
