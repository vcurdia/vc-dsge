function out = smcmutate(obj,in)

% smcmutate
%
% One RWMH mutation sweep for a block of SMC particles at tempering level phi.
% This is the SMC analogue of mcmcchain's inner Metropolis loop, but it:
%   - targets the TEMPERED posterior  phi*loglik + logprior  (not the full
%     posterior),
%   - operates on a block of particles at once (the parallel unit in smc.m),
%   - keeps everything in memory (no disk streaming),
%   - carries each particle's (loglik, logprior) so smc.m can reweight/temper
%     without recomputing the likelihood.
%
% This function is designed to be the body of a parfor iteration in smc.m: one
% call mutates one block of particles independently of the others.
%
% Input struct "in" fields:
%   Particles   np x nb matrix of particles (estimated-parameter space), nb =
%               block size, np = Post.NEstimate.
%   LogLik      1 x nb current log-likelihood of each particle.
%   LogPrior    1 x nb current log-prior of each particle.
%   Phi         scalar tempering level in [0,1].
%   CholJump    np x np lower-triangular Cholesky factor of the proposal
%               covariance (so proposal = x + CholJump*randn(np,1)).
%   NMHSteps    number of Metropolis steps per particle in this sweep.
%   Seed        (optional) rng seed for reproducibility inside the parfor unit.
%
% Output struct "out" fields:
%   Particles   np x nb mutated particles.
%   LogLik      1 x nb updated log-likelihoods.
%   LogPrior    1 x nb updated log-priors.
%   NAccept     scalar number of accepted Metropolis steps in this block.
%   NSteps      scalar total Metropolis steps attempted in this block
%               (= nb*NMHSteps), so acceptance rate = NAccept/NSteps.
%
% See also:
% DSGE.Model, smc, smcdiagnostics, postlpdf, mcmcchain
%
% ...........................................................................
%
% Created: 2026-09-25 by Vasco Curdia (SMC support)
% Copyright 2026 Vasco Curdia


%% unpack
X = in.Particles;
loglik = in.LogLik;
logprior = in.LogPrior;
phi = in.Phi;
C = in.CholJump;
nmh = in.NMHSteps;
[np,nb] = size(X);

if isfield(in,'Seed') && ~isempty(in.Seed)
    rng(in.Seed);
end

%% tempered target: prior and likelihood evaluated separately.
% Purely additive: uses priorlpdf + loglh directly (does NOT modify postlpdf),
% so nothing here can affect the standard MCMC path. The parameter subvector is
% expanded to the full vector once per proposal (as postlpdf would). See the
% local subfunction tempparts below.
opSolve = struct('Verbose',0);

%% Metropolis sweeps
nAccept = 0;
for j=1:nb
    x0 = X(:,j);
    llik0 = loglik(j);
    lpri0 = logprior(j);
    tgt0 = phi*llik0 + lpri0;
    for k=1:nmh
        xc = x0 + C*randn(np,1);
        [lpric,llikc] = tempparts(obj,xc,opSolve);
        tgtc = phi*llikc + lpric;
        % accept/reject (tgtc can be -inf -> exp gives 0 -> reject)
        if log(rand) < (tgtc - tgt0)
            x0 = xc;
            llik0 = llikc;
            lpri0 = lpric;
            tgt0 = tgtc;
            nAccept = nAccept + 1;
        end
    end
    X(:,j) = x0;
    loglik(j) = llik0;
    logprior(j) = lpri0;
end

%% pack
out.Particles = X;
out.LogLik = loglik;
out.LogPrior = logprior;
out.NAccept = nAccept;
out.NSteps = nb*nmh;

end


% =========================================================================
function [lpri,llik] = tempparts(obj,xsub,opSolve)
% Prior and likelihood for a proposal, evaluated separately (for tempering).
% Additive: uses priorlpdf + loglh directly; does NOT touch postlpdf.
xf = obj.expandparam(xsub);
lpri = obj.priorlpdf(xf);
if lpri==-inf
    llik = -inf;
else
    llik = obj.loglh(xf,opSolve);
end
end
