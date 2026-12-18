function Mats = evalmats(obj,x,op)

% evalmats
%
% Stage 1 of solveree: evaluate the model matrices, obj.mats(x,op), and
% check the structural matrices for NaN/Inf. Sets Mats.Status = 0 (with a
% StatusMessage) on failure; the caller must stop on Status = 0.
%
% op is the options struct built by solveree (FID, Verbose, ...).
%
% See also: DSGE.Model.solveree
%
% Created: 2026-12-17 (redesign WP2; code moved verbatim from solveree)

fid = op.FID;

Mats = obj.mats(x,op);
if ~Mats.Status
    if op.Verbose
        fprintf(fid,'Warning: %s\n',Mats.StatusMessage);
    end
    return
end

Mats = checkgammafinite(Mats,op);
end
