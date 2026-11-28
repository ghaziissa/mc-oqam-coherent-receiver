function [YI, YQ] = deserialize_oqam_active_axes(U, subcarriers)
%DESERIALIZE_OQAM_ACTIVE_AXES Inverse of SERIALIZE_OQAM_ACTIVE_AXES.
% Undoes the interleaving and the -j applied to the Q rail.
number_of_symbols = size(U, 2)/2;
YI = complex(zeros(3, number_of_symbols));
YQ = complex(zeros(3, number_of_symbols));
for position = 1:3
    if mod(subcarriers(position), 2) ~= 0
        YQ(position, :) = 1j*U(position, 1:2:end);
        YI(position, :) = U(position, 2:2:end);
    else
        YI(position, :) = U(position, 1:2:end);
        YQ(position, :) = 1j*U(position, 2:2:end);
    end
end
end
