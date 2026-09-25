function [lh,Mats,StateVartt,SIGtt] = loglh(obj,x,varargin)

% loglh
%
% Log-likelihood of the data given a parameter vector, via the Kalman filter.
% This is the likelihood piece of postlpdf, factored out so that it can be
% reused on its own -- in particular by the SMC sampler, which tempers the
% likelihood separately from the prior (target = phi*loglik + logprior).
%
% Usage:
%   lh = obj.loglh(x)
%   [lh,Mats,StateVartt,SIGtt] = obj.loglh(x,op)
%   [lh,...] = obj.loglh(x,Mats)   % reuse a precomputed solveree result
%
% Inputs:
%   x    parameter vector. May be the estimated-only subset (length
%        Post.NEstimate) or the full vector (length Param.N); it is expanded
%        automatically, matching postlpdf.
%   op   (optional) options struct passed through to solveree (FID, Verbose,
%        FastGensys, ...). If a struct with a .Status field is passed instead
%        (i.e. an already-solved Mats), solveree is skipped and it is reused.
%
% Outputs:
%   lh          scalar log-likelihood. Returns -inf if the model fails to solve.
%   Mats        the solveree result (so callers can reuse it).
%   StateVartt  filtered states (StateVar.N x T), as in postlpdf.
%   SIGtt       filtered state covariances (StateVar.N x StateVar.N x T).
%
% Notes:
%   - The likelihood is accumulated only over t>NPreSample, and the
%     (2*pi) normalization is applied exactly as in postlpdf, so that
%     loglh(x) + priorlpdf(expandparam(x)) reproduces postlpdf(x) whenever the
%     model solves.
%
% See also:
% DSGE.Model, postlpdf, solveree
%
% ...........................................................................
%
% Created: 2026-09-25 by Vasco Curdia (SMC support)
% Copyright 2026 Vasco Curdia


%% Options / optional reuse of a precomputed Mats
op.FID = 1;
op.Verbose = 0;
Mats = [];
if nargin>2 && isstruct(varargin{1}) && isfield(varargin{1},'Status')
    % caller passed an already-solved Mats to reuse
    Mats = varargin{1};
else
    op = updateoptions(op,varargin{:});
end

%% convert param vector
if size(x,1)<obj.Param.N
    x = obj.expandparam(x);
end

%% Get Mats (unless reusing)
if isempty(Mats)
    Mats = obj.solveree(x,op);
end
if ~Mats.Status
    lh = -inf;
    StateVartt = [];
    SIGtt = [];
    return
end

%% Kalman Filter
lh = 0;
stt = Mats.KF.s00;
sigtt = Mats.KF.sig00;
StateVartt = zeros(obj.StateVar.N,obj.Data.T);
SIGtt = zeros(obj.StateVar.N,obj.StateVar.N,obj.Data.T);
DataDetrended = obj.Data.Values-Mats.KF.ObsVarBar';
for t=1:obj.Data.T
    idxNoNaN = ~isnan(DataDetrended(t,:));
    [stt,sigtt,lht,ObsVarhat] = kf(DataDetrended(t,idxNoNaN)',...
                                  Mats.ObsEq.H(idxNoNaN,:),stt,sigtt,...
                                  Mats.REE.G1,Mats.REE.G2);
    if t>obj.Data.NPreSample
        lh = lh + lht*[1;1];
    end
    StateVartt(:,t) = stt;
    SIGtt(:,:,t) = sigtt;
end

%% Add normalization (same as postlpdf)
lh = lh - sum(sum(~isnan(obj.Data.Values(obj.Data.NPreSample+1:obj.Data.T,:))))...
     /2*log(2*pi);

end
