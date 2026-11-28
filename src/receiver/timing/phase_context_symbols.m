function phase_symbols = phase_context_symbols(cfg,symbols)
%PHASE_CONTEXT_SYMBOLS 128-symbol phase context centred on a 16-symbol block,
% shifted inward at the frame edges.
% Context = the 16-symbol block plus 56 symbols on each side, kept at least
% 2*RRC span (64 symbols) away from both frame ends.
context_length = 128;
extra = (context_length-numel(symbols))/2;
guard = 2*cfg.rrc_span_symbols;
first = max(guard,min(symbols(1)-extra,cfg.number_of_symbols-guard-context_length));
phase_symbols = first+(0:context_length-1);
end
