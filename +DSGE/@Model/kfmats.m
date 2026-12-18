function Mats = kfmats(obj,Mats,op)

% kfmats
%
% Stage 5 of solveree: Kalman-filter quantities in Mats.KF (StateVarBar,
% ObsVarBar, s00, sig00, sig00rc). Only if the model has observables. If
% the unconditional variance can't be found it sets Mats.Status = 0 but,
% as before the redesign, does not stop the remaining stages.
%
% Note (kept for bitwise compatibility, see doc/redesign-progress.md): if
% obj.KFInitState is set, its value goes to a local s00 and KF.s00 is not
% set. Fix only as a separate, deliberate change.
%
% See also: DSGE.Model.solveree, lyapcsdvb
%
% Created: 2026-12-17 (redesign WP2; code moved verbatim from solveree)

fid = op.FID;
REE = Mats.REE;

if obj.ObsVar.N>0
    if all(REE.GBar(:)==0)
        KF.StateVarBar = zeros(obj.StateVar.N,1);
    else
        KF.StateVarBar = (eye(obj.StateVar.N)-REE.G1)\REE.GBar;
    end
    KF.ObsVarBar = Mats.ObsEq.HBar + Mats.ObsEq.H*KF.StateVarBar;

    if ~isempty(obj.KFInitState)
        s00 = obj.KFInitState;
    else
        KF.s00 = zeros(obj.StateVar.N,1);
    end

    if ~isempty(obj.KFInitVariance)
        sig00 = obj.KFInitVariance;
        sig00rc = 0;
    else
        [sig00,sig00rc] = lyapcsdvb(REE.G1,REE.G2*REE.G2',op.Verbose);
        sig00 = real(sig00); 
        sig00 = (sig00+sig00')/2;
        if sig00rc~=0
            Mats.Status = 0;
            Mats.StatusMessage = 'Could not find unconditional variance.';
            if op.Verbose
                fprintf(fid,'Warning: %s\n',Mats.StatusMessage);
            end
        end
    end
    KF.sig00 = sig00;
    KF.sig00rc = sig00rc;
    Mats.KF = KF;
end
end
