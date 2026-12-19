function [qhat,valid,reason] = computable_defect_bound(chiUpper,kappaV,etaBlk)
%COMPUTABLE_DEFECT_BOUND Computes an Arnoldi column-defect bound from block residuals.
% qhat = (chiUpper + kappaV*etaBlk)/(1-chiUpper) is valid only when
% 0 <= chiUpper < 1, kappaV > 0, and etaBlk >= 0.

qhat = NaN;
valid = false;
reason = "";
if ~(isscalar(chiUpper) && isfinite(chiUpper) && chiUpper >= 0 && chiUpper < 1)
    reason = "chi_upper_outside_[0,1)";
    return;
end
if ~(isscalar(kappaV) && isfinite(kappaV) && kappaV > 0)
    reason = "invalid_transform_condition_number";
    return;
end
if ~(isscalar(etaBlk) && isfinite(etaBlk) && etaBlk >= 0)
    reason = "invalid_block_residual";
    return;
end
qhat = (chiUpper+kappaV*etaBlk)/(1-chiUpper);
valid = isfinite(qhat) && qhat >= 0;
if ~valid, reason = "nonfinite_bound"; end
end
