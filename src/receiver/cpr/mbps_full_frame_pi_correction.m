function mbps = mbps_full_frame_pi_correction(mbps,rails,known_preamble,symbol_indices, ...
    preamble_symbols,pretrack,window_symbols)
%MBPS_FULL_FRAME_PI_CORRECTION Full-frame re-selection of the M-BPS integer-pi branch.
% The raw M-BPS phase plus the applied pretracker phase (rail midpoint) gives
% a doubled phasor exp(2j*phase); its dominant tone and a centred moving mean
% form a smooth trend that re-lifts the raw estimate modulo pi (the "final
% pass" of thesis Sec. 2.6). The common pi is chosen again on the edge
% preambles. The local M-BPS phase modulo pi is unchanged; the output is
% replaced only if some symbol's pi branch flips. Offline: it needs the
% complete frame.

%% 1. Doubled phasor of the total phase (raw M-BPS + pretracker), per symbol
raw = mbps.raw_phase_rad;
N = numel(raw);
pretracker_mid = (pretrack.phase_half(1:2:end)+pretrack.phase_half(2:2:end))/2;
t = (pretrack.t_half(1:2:end)+pretrack.t_half(2:2:end))/2;
t = t-t(1);
dt = median(diff(t));
q = exp(2j*(raw+pretracker_mid));
spectrum = abs(fft(q,N)).^2;

%% 2. Dominant tone of the doubled phasor (FFT bin, then fminbnd)
[~,peak] = max(spectrum);
bin = peak-1;
if bin>=ceil(N/2), bin = bin-N; end
omega0 = pi*bin/(N*dt);
binwidth = pi/(N*dt);
left = max(-pi/(2*dt),omega0-binwidth);
right = min(pi/(2*dt),omega0+binwidth);
objective = @(omega)-abs(sum(q.*exp(-2j*omega*t))).^2;
omega = fminbnd(objective,left,right,optimset('TolX',1e-12));
% The profile need not be unimodal: keep the best of the refined point, the
% FFT bin and the interval ends.
tone_candidates = [omega omega0 left right];
[~,winner] = min(arrayfun(objective,tone_candidates));
omega = tone_candidates(winner);

%% 3. Smooth trend = tone + centred moving mean of the de-toned phasor; re-lift
%  the raw M-BPS phase to the pi branch nearest the trend
smooth = movmean(q.*exp(-2j*omega*t),[window_symbols/2-1 window_symbols/2],'Endpoints','shrink');
trend = .5*unwrap(angle(smooth))+omega*t;
core = raw+pi*round((trend-pretracker_mid-raw)/pi);

%% 4. Common pi from the edge preambles; replace the output only if a branch flips
mask = symbol_indices>=0 & symbol_indices<preamble_symbols;
idx = symbol_indices(mask)+1;
scores = zeros(1,2);
for k = 0:1
    rotation = exp(-1j*(core(mask)+k*pi));
    for edge = [1 3]
        scores(k+1) = scores(k+1) ...
            +sum((real(rails.YI(edge,mask).*rotation)-known_preamble.edge_preamble_i(edge,idx)).^2) ...
            +sum((imag(rails.YQ(edge,mask).*rotation)-known_preamble.edge_preamble_q(edge,idx)).^2);
    end
end
[~,winner] = min(scores);
ambiguity = winner-1;
phase = core+ambiguity*pi;
if any(mod(round((mbps.phase_applied_rad-phase)/pi),2)~=0)
    mbps.YI_corrected = rails.YI.*exp(-1j*phase);
    mbps.YQ_corrected = rails.YQ.*exp(-1j*phase);
    mbps.phase_core_rad = core;
    mbps.phase_applied_rad = phase;
    mbps.selected_ambiguity_branch = ambiguity;
    mbps.ambiguity_scores = scores;
end
end
