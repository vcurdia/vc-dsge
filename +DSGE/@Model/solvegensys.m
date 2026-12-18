function Mats = solvegensys(obj,Mats,op)

% solvegensys
%
% Stage 3 of solveree: solve for the REE with gensys. With op.FastGensys
% it tries the fast Jae-Won gensys first and falls back to gensysvb if the
% solution is not normal. Sets Mats.REE (GBar, G1, G2, eu) and Mats.Status
% = 0 if eu is not [1;1].
%
% See also: DSGE.Model.solveree, gensysvb, fastgensysJaeWonvb
%
% Created: 2026-12-17 (redesign WP2; code moved verbatim from solveree)

fid = op.FID;

REE.GBar = [];
REE.G1 = [];
REE.G2 = [];
REE.eu = [0;0];
if op.FastGensys
    [REE.G1,REE.GBar,REE.G2,fmat,fwt,ywt,gev,REE.eu] = ...
        fastgensysJaeWonvb(Mats.StateEq.Gamma0,Mats.StateEq.Gamma1,...
                           Mats.StateEq.GammaBar,Mats.StateEq.Gamma2,...
                           Mats.StateEq.Gamma3,...
                           op.FID,op.Verbose,op.Div,op.RealSmall,op.UsePinv);
end
if ~op.FastGensys || ~all(REE.eu(:)==1)
    [REE.G1,REE.GBar,REE.G2,fmat,fwt,ywt,gev,REE.eu] = ...
        gensysvb(Mats.StateEq.Gamma0,Mats.StateEq.Gamma1,...
                 Mats.StateEq.GammaBar,Mats.StateEq.Gamma2,...
                 Mats.StateEq.Gamma3,...
                 op.FID,op.Verbose,op.Div,op.RealSmall,op.UsePinv);
end
Mats.REE = REE;
if ~all(REE.eu==1);
    Mats.Status = 0;
    Mats.StatusMessage = 'REE solution not normal.';
    if op.Verbose
        fprintf(fid,'Warning: %s\n',Mats.StatusMessage);
    end
    return
end
end
