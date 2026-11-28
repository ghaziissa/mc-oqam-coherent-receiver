function output_xy = apply_known_cde_dualpol(input_xy,parameters,SPS,guard,enabled)
%APPLY_KNOWN_CDE_DUALPOL Known-CD compensation on the guarded record, then crop.
% Only the accumulated CD (parameters.CD) is used as channel knowledge.
% Both branches crop the record back to the original frame (GUARD.original_indices).
if enabled
    compensated = CD_compensation(input_xy.', parameters, SPS, false);
    output_xy = compensated(guard.original_indices,:).';
else
    output_xy = input_xy(:,guard.original_indices);
end
end
