function [y,status,W] = sliding_window_tracking(r,receiver_settings,cde_filter)
%SLIDING_WINDOW_TRACKING Blind polarization tracking from Stokes second moments.
% Per-symbol Stokes vectors of the payload (after preamble + RRC span) feed
% 2048-symbol windows updated every 512 symbols. In each window, the component
% explained by the noise profile of the known CD compensation (CDE_FILTER) is
% projected out of the Stokes second-moment matrix; its minimum eigenvector is
% the unitary-CMA separation axis (closed-form Stokes CMA, thesis Eq. 4.8).
% The window estimates (knots) are aligned in row order and phase to their
% predecessor and interpolated along the SU(2) geodesic per sample (thesis
% Eq. 4.9). The X/Y order is resolved afterwards from the preamble.
%
% OUTPUT y      : polarization-compensated 2xN record
%        status : completion, knots (2x2 equalizers) and knot centres (samples)
%        W      : 2x2xN per-sample equalizer

%% 1. Payload window: skip the preamble, RRC span and stagger (whole symbols)
window = 2048;
update = 512;
L = receiver_settings.samples_per_symbol;
first = L*ceil((receiver_settings.preamble_symbols*L+receiver_settings.rrc_span_symbols*L+L/2)/L);
count = L*floor((min(size(r,2),receiver_settings.number_of_symbols*L)-first)/L);
N = count/L;
status = struct('completed',false,'termination_identifier',"slidingWindow:InsufficientSamples");
y = [];
W = [];
if N<window, return; end

%% 2. Per-symbol Stokes vectors (s1, s2, s3) and noise-profile values
profile = sliding_window_cde_noise_profile(cde_filter);
idx = first+(1:count);
a = r(1,idx);
b = r(2,idx);
z = conj(a).*b;
q = [2*real(z);2*imag(z);abs(a).^2-abs(b).^2];
Q = reshape(sum(reshape(q,3,L,N),2),3,N)/L;
profile = mean(reshape(profile(idx),L,N),1);

%% 3. One knot per window: windows start every UPDATE symbols, plus a last
%  window that ends at the frame end
starts = unique([1:update:N-window+1,N-window+1]);
knots = complex(zeros(2,2,numel(starts)));
% Prefix sums give every window's moments without rescanning. Rows of F: the
% six Stokes products, Stokes x profile (3 rows), profile^2.
F = [Q(1,:).^2;Q(2,:).^2;Q(3,:).^2;Q(1,:).*Q(2,:);Q(1,:).*Q(3,:);Q(2,:).*Q(3,:); ...
    Q.*profile;profile.^2];
S = [zeros(10,1),cumsum(F,2)];
for k = 1:numel(starts)
    first_symbol = starts(k);
    last_symbol = first_symbol+window-1;
    v = S(:,last_symbol+1)-S(:,first_symbol);
    % Stokes second-moment matrix with the noise-profile component regressed out.
    C = [v(1),v(4),v(5);v(4),v(2),v(6);v(5),v(6),v(3)];
    C = (C-v(7:9)*v(7:9)'/v(10))/window;
    C = (C+C')/2;
    % Separation axis = eigenvector of the smallest eigenvalue (must be unique).
    [U,e] = eig(C,'vector');
    [e,order] = sort(real(e));
    if e(2)<=e(1) || ~all(isfinite(e))
        status.termination_identifier = "slidingWindow:AlgebraicAxisDegeneracy";
        return
    end
    A = stokes_axis_equalizer(real(U(:,order(1))));
    % Keep successive knots continuous: same row order and row phases.
    if k>1
        [A,status.termination_identifier] = align_to_previous(A,knots(:,:,k-1));
        if status.termination_identifier~="", return; end
    end
    knots(:,:,k) = A;
end

%% 4. Interpolate the knots to every sample and apply the equalizer
centers = first+(starts-1)*L+(window*L-1)/2;
[y,W] = interpolate_knots(r,knots,centers);
status = struct('completed',true,'termination_identifier',"slidingWindow:TrackAvailable", ...
    'knots',knots,'centers_samples',centers);
end

function [W,failure] = align_to_previous(W,previous)
% Nearest row permutation and row phases to the previous knot.
failure = "";
overlap = W*previous';
scores = [abs(overlap(1,1))+abs(overlap(2,2)),abs(overlap(1,2))+abs(overlap(2,1))];
if scores(1)==scores(2), failure = "slidingWindow:AmbiguousContinuation"; return; end
if scores(2)>scores(1), W = W([2 1],:); end
z = diag(W*previous');
if ~all(abs(z)>0), failure = "slidingWindow:UndefinedPhaseTransport"; return; end
W = diag(conj(z)./abs(z))*W;
end

function [y,W] = interpolate_knots(r,knots,centers)
% Shortest SU(2) interpolation between knot centres; the ends are held.
N = size(r,2);
W = complex(zeros(2,2,N));
t = 0:N-1;
for k = 1:numel(centers)-1
    idx = find(t>=centers(k) & t<centers(k+1));
    u = (t(idx)-centers(k))/(centers(k+1)-centers(k));
    A = knots(:,:,k);
    B = knots(:,:,k+1);
    alpha = acos(max(-1,min(1,real(trace(B*A'))/2)));
    % Slerp weights: sin((1-u)*alpha)/sin(alpha) and sin(u*alpha)/sin(alpha).
    weight_a = (1-u).*sinc0((1-u)*alpha)/sinc0(alpha);
    weight_b = u.*sinc0(u*alpha)/sinc0(alpha);
    W(:,:,idx) = A.*reshape(weight_a,1,1,[])+B.*reshape(weight_b,1,1,[]);
end
idx = find(t<centers(1));
W(:,:,idx) = repmat(knots(:,:,1),1,1,numel(idx));
idx = find(t>=centers(end));
W(:,:,idx) = repmat(knots(:,:,end),1,1,numel(idx));
y = reshape(pagemtimes(W,reshape(r,2,1,N)),2,N);
end

function v = sinc0(x)
% sin(x)/x with its limit 1 at x = 0.
v = ones(size(x));
idx = x~=0;
v(idx) = sin(x(idx))./x(idx);
end
