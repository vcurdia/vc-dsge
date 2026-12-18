function Mats = postsolve(obj,x,Mats,op)

% postsolve
%
% Stage 4 of solveree, after gensys and before the Kalman-filter matrices.
% It may edit only ObsEq and AuxEq rows, never Mats.REE or StateEq. Today
% it only runs the optional user hook obj.PostSolveFcn; actual-model
% projections (redesign WP4) will be built here.
%
% PostSolveFcn: name (char) of a function with signature
%     Mats = f(obj,x,Mats,op)
% Empty (default) = no-op. The hook may set Mats.Status = 0 to reject the
% draw. It is an error for the hook to change REE or StateEq, or the size
% of any ObsEq/AuxEq matrix.
%
% See also: DSGE.Model.solveree, DSGE.Model.presolve
%
% Created: 2026-12-17 (redesign WP2)

if isempty(obj.PostSolveFcn)
    return
end
REE = Mats.REE;
StateEq = Mats.StateEq;
sz = matsizes(Mats);
Mats = feval(obj.PostSolveFcn,obj,x,Mats,op);
if ~isequaln(REE,Mats.REE) || ~isequaln(StateEq,Mats.StateEq)
    error('DSGE:postsolve:ree',...
          'PostSolveFcn %s must not change REE or StateEq.',obj.PostSolveFcn)
end
if ~isequal(sz,matsizes(Mats))
    error('DSGE:postsolve:size',...
          'PostSolveFcn %s changed the size of the model matrices.',obj.PostSolveFcn)
end
if ~Mats.Status && op.Verbose
    fprintf(op.FID,'Warning: %s\n',Mats.StatusMessage);
end
end
