function Mats = checkgammafinite(Mats,op)
% checkgammafinite  NaN/Inf check of the StateEq matrices (solveree
% stages). Code moved verbatim from solveree (redesign WP2, 2026-12-17).
fid = op.FID;
gsInput = [Mats.StateEq.Gamma0(:);Mats.StateEq.Gamma1(:);...
           Mats.StateEq.GammaBar(:);Mats.StateEq.Gamma2(:);...
                           Mats.StateEq.Gamma3(:)];
if any(isnan(gsInput)) || any(isinf(gsInput))
    Mats.Status = 0;
    Mats.StatusMessage = 'Model equations contain NAN or INF elements.';
    if op.Verbose
        fprintf(fid,'Warning: %s\n',Mats.StatusMessage);
    end
end
end
