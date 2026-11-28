function W = stokes_axis_equalizer(v)
%STOKES_AXIS_EQUALIZER Unitary 2x2 demultiplexer whose output basis is the
% Stokes axis v: rows are the eigenvectors of v(1)*sx + v(2)*sy + v(3)*sz.
% Rows follow decreasing eigenvalue (+1 first): output 1 is aligned with +v.
n = v/norm(v);
A = [n(3), n(1)-1j*n(2); n(1)+1j*n(2), -n(3)];
[U,e] = eig(A,'vector');
[~,order] = sort(real(e),'descend');
W = U(:,order)';
end
