function waveform_xy = build_known_dualpol_oqam_preamble(receiver_settings,known_preamble)
%BUILD_KNOWN_DUALPOL_OQAM_PREAMBLE Noise-free X/Y waveform of the known preamble
% (all three subcarriers, I and Q). Samples after the preamble contain only its
% pulse tails and must not be used as a payload model; known-only samples end
% at zero-based index preamble_symbols*samples_per_symbol-1.
% Same construction as the transmitter (generate_dualpol_mc_oqam), applied to
% the known preamble symbols only.
L = receiver_settings.samples_per_symbol;
P = receiver_settings.preamble_symbols;
h = rrc_pulse(receiver_settings.rrc_rolloff,receiver_settings.rrc_span_symbols,L);
half = L/2;
rail_samples = P*L;
shaped_samples = rail_samples+numel(h)-1;
number_of_samples = shaped_samples+half;
sample_index = 0:number_of_samples-1;
waveform_xy = complex(zeros(2,number_of_samples));
names = {'x','y'};
for polarization = 1:2
    item = known_preamble.(names{polarization});
    one = complex(zeros(1,number_of_samples));
    for position = 1:numel(receiver_settings.subcarriers)
        subcarrier = receiver_settings.subcarriers(position);
        impulses_i = zeros(1,rail_samples);
        impulses_q = zeros(1,rail_samples);
        impulses_i(1:L:end) = item.preamble_i(position,:);
        impulses_q(1:L:end) = item.preamble_q(position,:);
        shaped_i = conv(impulses_i,h);
        shaped_q = conv(impulses_q,h);
        % Stagger: the edges delay I by T/2, the centre delays Q by T/2.
        odd = double(mod(subcarrier,2)~=0);
        delay_i = odd*half;
        delay_q = (1-odd)*half;
        branch = complex(zeros(1,number_of_samples));
        branch(delay_i+(1:shaped_samples)) = shaped_i;
        branch(delay_q+(1:shaped_samples)) = ...
            branch(delay_q+(1:shaped_samples))+1j*shaped_q;
        one = one+branch.*exp(1j*2*pi*subcarrier*sample_index/L);
    end
    waveform_xy(polarization,:) = one;
end
end
