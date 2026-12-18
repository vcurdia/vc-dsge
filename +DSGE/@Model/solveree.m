function Mats = solveree(obj,x,varargin)

% solveree
%
% Evaluates model matrices and useses gensys to solve for the REE and KF
%
% Option: FastGensys (logical)
% If set to 0 (default) it uses the original Chris Sims verion. If set to 1 it
% uses the fast gensys from Jae Won and if it does not yield a normal solution 
% it runs the original gensys.
% 
% Other options available
%
% Stages (redesign WP2, 2026-12-17). solveree runs, in order, and returns
% as soon as Mats.Status = 0 (except kfmats, which as before flags a
% missing unconditional variance but lets fullsolution run):
%   Mats = obj.evalmats(x,op);       % obj.mats(x,op) + NaN/Inf checks
%   Mats = obj.presolve(x,Mats,op);  % PreSolveFcn hook (WP4: projections)
%   Mats = obj.solvegensys(Mats,op); % fast/regular gensys, eu
%   Mats = obj.postsolve(x,Mats,op); % PostSolveFcn hook (WP4: projections)
%   Mats = obj.kfmats(Mats,op);      % StateVarBar, ObsVarBar, s00, sig00
%   Mats = obj.fullsolution(Mats);   % gbar, g1, g2
%
% Usage:
%   Mats = solveree(obj,x)
%   Mats = solveree(obj,x,varargin)
%
% See also:
% DSGE.Model, DSGE.Model.genmats, gensys, gensysvb, fastgensysJaeWonvb
%
% ...........................................................................
% 
% Created: January 25, 2016 by Vasco Curdia
% Copyright 2016-2018 by Vasco Curdia


% Default options
op.FID = 1;
op.Verbose = 0;
op.FastGensys = 0;
op.Div = [];
op.RealSmall = [];
op.UsePinv = 0;
op = updateoptions(op,obj.GensysOptions,varargin{:});

%% Stages
Mats = obj.evalmats(x,op);
if ~Mats.Status, return, end
Mats = obj.presolve(x,Mats,op);
if ~Mats.Status, return, end
Mats = obj.solvegensys(Mats,op);
if ~Mats.Status, return, end
Mats = obj.postsolve(x,Mats,op);
if ~Mats.Status, return, end
Mats = obj.kfmats(Mats,op);
Mats = obj.fullsolution(Mats);
end
