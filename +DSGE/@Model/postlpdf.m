function p = postlpdf(obj,x,varargin)

% postlpdf
% 
% posterior log-pdf function
%
% see also:
% DSGE.Posterior
%
% ............................................................................
%
% Created: March 23, 2017
% Copyright (C) 2017 Vasco Curdia

%% Options
op.FID = 1;
op.Verbose = 0;
op = updateoptions(op,varargin{:});

%% convert param vector
if size(x,1)<obj.Param.N
    x = obj.expandparam(x);
end

%% Evaluate prior log-pdf
p = obj.priorlpdf(x);
if p==-inf, return, end

%% Get Mats
Mats = obj.solveree(x,op);
if ~Mats.Status
    p = -inf;
    return
end

%% Kalman filter (redesign WP3): the prior is the accumulator's starting
% value, so the sum is prior + lh_1 + ... + lh_T - norm, in the same order
% as before (bitwise identical; prior + loglh would not be).
p = obj.kalmanfilter(Mats,obj.Data,'LH0',p,'KeepStates',0);
