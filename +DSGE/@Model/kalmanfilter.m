function [lh,StateVartt,SIGtt] = kalmanfilter(obj,Mats,data,varargin)

% kalmanfilter
%
% Log-likelihood of the data by the Kalman filter, given a solved Mats
% (from solveree, with Status = 1). This is the filter loop that postlpdf
% and loglh used to repeat line for line (redesign WP3, 2026-12-17).
%
% Usage:
%   lh = obj.kalmanfilter(Mats)
%   [lh,StateVartt,SIGtt] = obj.kalmanfilter(Mats,data,op)
%
% Inputs:
%   Mats  solveree output (REE.G1, REE.G2, ObsEq.H, KF.s00, KF.sig00,
%         KF.ObsVarBar).
%   data  DSGE.Data (Values, T, NPreSample); [] = obj.Data.
%   op    options (struct or name-value):
%         LH0         starting value of the accumulator (default 0). The
%                     result is LH0 + sum_t lh_t - norm, summed in exactly
%                     this order. postlpdf passes the log prior here, so
%                     that its result stays bitwise identical to the
%                     pre-redesign code (prior + loglh is NOT, see
%                     test/redesign/fixtures/MANIFEST.md).
%         KeepStates  store the filtered states/covariances (default 1;
%                     postlpdf uses 0). Does not affect lh.
%
% Outputs:
%   lh          LH0 + log-likelihood over t > NPreSample, minus the
%               normalization (number of non-NaN observations)/2*log(2*pi).
%   StateVartt  filtered states, StateVar.N x T (empty if KeepStates = 0).
%   SIGtt       filtered covariances, StateVar.N x StateVar.N x T (idem).
%
% The filter step is kfstep (private), a verbatim copy of Sims' kf.m.
% Measurement errors are states (no R matrix); see design doc 6.2 for the
% possible future rework.
%
% See also: DSGE.Model.loglh, DSGE.Model.postlpdf, DSGE.Model.solveree
%
% Created: 2026-12-17 (redesign WP3; loop moved verbatim from postlpdf)

op.LH0 = 0;
op.KeepStates = 1;
op = updateoptions(op,varargin{:});
if nargin<3 || isempty(data)
    data = obj.Data;
end

lh = op.LH0;
stt = Mats.KF.s00;
sigtt = Mats.KF.sig00;
if op.KeepStates
    StateVartt = zeros(obj.StateVar.N,data.T);
    SIGtt = zeros(obj.StateVar.N,obj.StateVar.N,data.T);
else
    StateVartt = [];
    SIGtt = [];
end
DataDetrended = data.Values-Mats.KF.ObsVarBar';
for t=1:data.T
    idxNoNaN = ~isnan(DataDetrended(t,:));
    [stt,sigtt,lht,ObsVarhat] = kfstep(DataDetrended(t,idxNoNaN)',...
                                       Mats.ObsEq.H(idxNoNaN,:),stt,sigtt,...
                                       Mats.REE.G1,Mats.REE.G2); %#ok<ASGLU>
    if t>data.NPreSample
        lh = lh + lht*[1;1];
    end
    if op.KeepStates
        StateVartt(:,t) = stt;
        SIGtt(:,:,t) = sigtt;
    end
end
lh = lh - sum(sum(~isnan(data.Values(data.NPreSample+1:data.T,:))))...
     /2*log(2*pi);
end
