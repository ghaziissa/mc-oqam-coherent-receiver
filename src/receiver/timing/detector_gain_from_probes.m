function estimate = detector_gain_from_probes(offsets,responses)
%DETECTOR_GAIN_FROM_PROBES Robust timing-detector gain Kd from symmetric probes.
% Kd is the median of the four symmetric slopes. The estimate is eligible when
% all slopes agree in sign and the uncertainty interval
% Kd +/- (1.4826*MAD + max leave-one-out median change) stays within [0.5,2]*Kd.
% (thesis Eqs. 3.19, A.11 and A.12)
offsets=offsets(:).'; responses=responses(:).';
deltas=unique(abs(offsets(offsets~=0)));
slopes=zeros(size(deltas));
for k=1:numel(deltas)
    minus=find(abs(offsets+deltas(k))<1e-12,1);
    plus=find(abs(offsets-deltas(k))<1e-12,1);
    slopes(k)=(responses(plus)-responses(minus))/(2*deltas(k));
end
Kd=median(slopes);
% Robust uncertainty: MAD scaled to a Gaussian sigma, plus the largest change
% of the median when one probe scale is left out.
MAD=median(abs(slopes-Kd)); robust_sigma=1.4826*MAD;
loo=zeros(size(slopes));
for k=1:numel(slopes), loo(k)=median(slopes((1:end)~=k)); end
half_width=robust_sigma+max(abs(loo-Kd));
interval=sort([Kd-half_width Kd+half_width]);
g_interval=sort(interval/Kd);
% Eligible: finite, non-zero, all slopes with the median's sign, interval
% excluding zero and inside [0.5, 2]*Kd.
eligible=all(isfinite([Kd interval])) && abs(Kd)>1e-8 ...
    && mean(sign(slopes)==sign(Kd))==1 && interval(1)*interval(2)>0 ...
    && g_interval(1)>=.5 && g_interval(2)<=2;
estimate=struct('Kd',Kd,'eligible',eligible);
end
