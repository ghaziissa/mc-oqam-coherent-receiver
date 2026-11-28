function theta = detector_phase_search(x)
%DETECTOR_PHASE_SEARCH Phase protection: pi-periodic phase for the timing detector.
% Eight coarse hypotheses k*pi/8, then four fine ones around the winner
% (thesis Appendix A.3), scored by the edge-subcarrier active-axis metric
% sum((|Re|-1)^2+(|Im|-1)^2) of thesis Eq. 3.18. Only the edge subcarriers
% (positions 1 and 3) enter the metric. The angle rotates the detector input
% only; the rails passed to the carrier recovery stay unrotated.
coarse_grid = (0:7)*pi/8;
[~,coarse_index] = min(phase_metric(x,coarse_grid));
% Fine candidates at +-pi/64 and +-3*pi/64 around the coarse winner (modulo pi).
delta_theta = pi/32;
fine_offsets = [-1.5 -.5 .5 1.5]*delta_theta;
fine_grid = mod(coarse_grid(coarse_index)+fine_offsets,pi);
[~,fine_index] = min(phase_metric(x,fine_grid));
theta = fine_grid(fine_index);
end

function metric = phase_metric(x,angles)
% Active-axis cost (thesis Eq. 3.18), summed over both edges:
% sum (|Re{Y^I e^{-j theta}}| - 1)^2 + (|Im{Y^Q e^{-j theta}}| - 1)^2.
metric = zeros(1,numel(angles));
for k = 1:numel(angles)
    rotation = exp(-1j*angles(k));
    for position = [1 3]
        active_i = real(x.branches{position}(x.index_i{position})*rotation);
        active_q = imag(x.branches{position}(x.index_q{position})*rotation);
        metric(k) = metric(k)+sum((abs(active_i)-1).^2+(abs(active_q)-1).^2);
    end
end
end
