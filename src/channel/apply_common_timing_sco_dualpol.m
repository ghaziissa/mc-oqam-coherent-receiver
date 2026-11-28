function output_xy = apply_common_timing_sco_dualpol(input_xy,relative_index,padding,cfg)
%APPLY_COMMON_TIMING_SCO_DUALPOL One receiver sampling clock shared by X and Y.
% With a clock offset the record is FFT-upsampled and read with cubic Lagrange
% interpolation at the skewed positions; otherwise a static FFT delay is used.
% Model: r[l] = x((1-eps)*l*T/L - eta0*T), eps = ppm*1e-6, eta0 in symbols.
L=cfg.samples_per_symbol;
epsilon=cfg.clock_offset_ppm*1e-6;
output_xy=complex(zeros(size(input_xy)));
if epsilon~=0
    % Read positions on the upsampled grid: skewed clock minus the static
    % delay, shifted by the guard so that index 0 is the first padded sample.
    positions=(relative_index*(1-epsilon)-cfg.timing_offset_symbols*L) ...
        *cfg.channel_interpolation+padding*cfg.channel_interpolation;
    for branch=1:2
        grid=fft_upsample(input_xy(branch,:),cfg.channel_interpolation);
        output_xy(branch,:)=cubic_lagrange(grid,positions);
    end
else
    % No SCO: exact FFT delay of eta0*L samples, zero-padded against wrap-around.
    for branch=1:2
        padded=[zeros(1,cfg.static_delay_padding),input_xy(branch,:), ...
            zeros(1,cfg.static_delay_padding)];
        f=[0:ceil(numel(padded)/2)-1,-floor(numel(padded)/2):-1] ...
            /numel(padded);
        delayed=ifft(fft(padded).*exp(-1j*2*pi*f ...
            *cfg.timing_offset_symbols*L));
        output_xy(branch,:)=delayed(cfg.static_delay_padding ...
            +(1:size(input_xy,2)));
    end
end
end

function upsampled=fft_upsample(signal,factor)
% Ideal band-limited upsampling by zero-padding the centred spectrum.
N=numel(signal);
spectrum=fftshift(fft(signal));
M=N*factor;
padded=zeros(1,M);
first=floor((M-N)/2)+1;
padded(first:first+N-1)=spectrum;
upsampled=ifft(ifftshift(padded))*factor;
end

function interpolated=cubic_lagrange(signal,positions)
% Four-point cubic Lagrange read at fractional zero-based POSITIONS; indices
% are clamped at the record ends.
base=floor(positions);
mu=positions-base;
indices=[base-1;base;base+1;base+2]+1;
indices=max(1,min(numel(signal),indices));
c0=-mu.*(mu-1).*(mu-2)/6;
c1=(mu+1).*(mu-1).*(mu-2)/2;
c2=-(mu+1).*mu.*(mu-2)/2;
c3=(mu+1).*mu.*(mu-1)/6;
interpolated=c0.*signal(indices(1,:))+c1.*signal(indices(2,:)) ...
    +c2.*signal(indices(3,:))+c3.*signal(indices(4,:));
end
