function [U, t_half] = serialize_oqam_active_axes(YI, YQ, subcarriers, ...
    physical_times_I, physical_times_Q)
%SERIALIZE_OQAM_ACTIVE_AXES Chronological 3-by-2N active-axis sequence.
%   n = 0: I(k), -j Q(k);   n = +/-1: -j Q(k), I(k).
% The -j puts the Q rail on the same real decision axis as the I rail.
% T_HALF is the common half-symbol time grid.
[number_of_subcarriers, number_of_symbols] = size(YI);
U = complex(zeros(number_of_subcarriers, 2*number_of_symbols));
active_times = zeros(size(U));
% Edges: Q (at m) before I (at m + 1/2); centre: I before Q. Each column then
% holds samples taken at the same instant on all three subcarriers.
for position = 1:number_of_subcarriers
    if mod(subcarriers(position), 2) ~= 0
        U(position, 1:2:end) = -1j*YQ(position, :);
        U(position, 2:2:end) = YI(position, :);
        active_times(position, 1:2:end) = physical_times_Q(position, :);
        active_times(position, 2:2:end) = physical_times_I(position, :);
    else
        U(position, 1:2:end) = YI(position, :);
        U(position, 2:2:end) = -1j*YQ(position, :);
        active_times(position, 1:2:end) = physical_times_I(position, :);
        active_times(position, 2:2:end) = physical_times_Q(position, :);
    end
end
t_half = mean(active_times, 1);
end
