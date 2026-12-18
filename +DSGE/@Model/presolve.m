function Mats = presolve(obj,x,Mats,op)

% presolve
%
% Stage 2 of solveree, between the model matrices and gensys. It may edit
% the StateEq (Gamma) rows and the ObsEq/AuxEq rows. Today it only runs
% the optional user hook obj.PreSolveFcn; switched-regime projections
% (redesign WP4) will be built here.
%
% PreSolveFcn: name (char) of a function with signature
%     Mats = f(obj,x,Mats,op)
% Empty (default) = no-op. The hook may set Mats.Status = 0 to reject the
% draw. After the hook, the size/class/realness of every matrix must be
% unchanged (else error: a programming bug, it stops the run), and the
% Gamma, ObsEq and AuxEq matrices are re-checked for NaN/Inf (Status = 0).
% The hook must not modify obj (changes would stay on parfor workers).
%
% See also: DSGE.Model.solveree, DSGE.Model.postsolve
%
% Created: 2026-12-17 (redesign WP2)

if isempty(obj.PreSolveFcn)
    return
end
sz = matsizes(Mats);
Mats = feval(obj.PreSolveFcn,obj,x,Mats,op);
if ~Mats.Status
    if op.Verbose
        fprintf(op.FID,'Warning: %s\n',Mats.StatusMessage);
    end
    return
end
if ~isequal(sz,matsizes(Mats))
    error('DSGE:presolve:size',...
          'PreSolveFcn %s changed the size of the model matrices.',obj.PreSolveFcn)
end
Mats = checkgammafinite(Mats,op);
if ~Mats.Status, return, end
Mats = checkobsfinite(Mats,op);
end
