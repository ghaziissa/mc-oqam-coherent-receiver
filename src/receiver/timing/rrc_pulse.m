function h = rrc_pulse(beta,span,L)
%RRC_PULSE Unit-energy root-raised-cosine pulse of the receiver.
% 129 taps for span 32 and L = 4; the singular points t = 0 and |t| = T/(4*beta)
% take their limits. Same pulse shape as the transmitter's.
t = (-span*L/2:span*L/2)/L;
h = zeros(size(t));
for k = 1:numel(t)
    x = t(k);
    if abs(x)<1e-12
        h(k) = 1-beta+4*beta/pi;
    elseif abs(abs(x)-1/(4*beta))<1e-9
        h(k) = beta/sqrt(2)*((1+2/pi)*sin(pi/(4*beta)) ...
            +(1-2/pi)*cos(pi/(4*beta)));
    else
        h(k) = (sin(pi*x*(1-beta))+4*beta*x*cos(pi*x*(1+beta))) ...
            /(pi*x*(1-(4*beta*x)^2));
    end
end
h = h/sqrt(sum(h.^2));
end
