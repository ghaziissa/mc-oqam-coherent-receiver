function J = jones_trajectory(t,J0,motion)
%JONES_TRAJECTORY Smooth unitary polarization rotation J(t)*J0 (channel only).
% t is in seconds relative to the pre-CD waveform origin. motion.total_stokes_deg
% bounds the Stokes-sphere arc length over [0,motion.duration_s]; "linear" rotates
% about one axis, "general" adds a sinusoidal second axis.
% OUTPUT J: 2x2xnumel(t) unitary matrices.
u = t/motion.duration_s;
theta = deg2rad(motion.total_stokes_deg);
switch motion.kind
    case "linear"
        a = theta*u;
        b = zeros(size(u));
    case "general"
        a = theta*u/2;
        b = theta*sin(2*pi*u)/(4*pi);
    otherwise
        error('channel:TrajectoryKind','Unknown motion kind "%s".',motion.kind);
end
c = cos(a/2);
s = sin(a/2);
C = cos(b/2);
S = sin(b/2);
% exp(-i*a*sigma_y/2) exp(-i*b*sigma_x/2) J0.
G = complex(zeros(2,2,numel(t)));
G(1,1,:) = c.*C+1j*s.*S;
G(1,2,:) = -s.*C-1j*c.*S;
G(2,1,:) = s.*C-1j*c.*S;
G(2,2,:) = c.*C-1j*s.*S;
J = pagemtimes(G,J0);
end
