% estimatedsge
%
% Example of how to estimate a DSGE using the VC-DSGE toolbox. It assumes that
% the DSGE was previously setup by setupdsge.
%
% This script mirrors the mature multi-stage estimation workflow used in
% production projects, scaled down so the bundled example model runs quickly:
%
%   1. Open a parallel pool (chains and, later, SMC particles run in parallel).
%   2. MaxPost (guarded so it is skipped if already done) -> mode + Hessian.
%   3. Staged MCMC: each stage grows the number of draws and re-calibrates the
%      jump distribution from the previous stage's draws. Stages already
%      completed are skipped; a partially-completed stage is augmented.
%   4. Simulate from the posterior sample after each stage.
%
% See also:
% setupdsge, DSGE.Model, DSGE.Prior, DSGE.Posterior, DSGE.Data
%
% ...........................................................................
%
% Created: January 21, 2016 by Vasco Curdia
%
% Copyright (C) 2016-2026 Vasco Curdia


%% Preamble
clear all
setpath
rng(0)

% Spec
specname = 'mydsge';

%% Load DSGE
cd(specname)
load(specname)
fprintf('Model: %s\n\n',model.Name)

%% Options and settings
op.sim.List = {'IRF','States'};

%% Parallel pool
% Chains (and, when available, SMC particles) run in parallel. Set NumWorkers
% to match the machine; the example uses a small pool so it runs anywhere.
c = parcluster('Processes');
c.NumWorkers = 4;
c.parpool(4)
clear c

%% MaxPost
% Guarded: only runs if not already done, so re-running the script resumes.
if ~model.Post.MaxPost
    vcdiary(specname,'maxpost')
    tt.start('maxpost')
    op.MaxPost.NMax = 10; %10
    model.maxpost(op.MaxPost)
    save([specname,'-maxpost'])
    model.sim(op.sim,'Dist','PostMode')
    save(specname)
    tt.stop('maxpost')
    diary off
end

%% MCMC
% Staged workflow: stage 1 is a short calibration/tuning run; later stages grow
% the sample. Each stage re-calibrates the jump distribution (mcmc does this
% automatically when not augmenting) and rebuilds the proposal covariance from
% the previous stage. Completed stages are skipped; a partially-completed stage
% is augmented rather than restarted. NDrawsKeep thins each stored chain.
for s=1:2
    vcdiary(specname,sprintf('mcmc-%.0f',s))
    if s<model.Post.MCMCStage
        fprintf('MCMC Stage %.0f already completed previously.\n',s)
        continue
    elseif s==model.Post.MCMCStage
        fprintf('Augmenting MCMC Stage %.0f\n',s)
        op.MCMC.Augment = 1;
    else
        model.Post.MCMCStage = s;
        op.MCMC.Augment = 0;
    end
    tt.start(sprintf('mcmc%.0f',s))
    op.MCMC.NDrawsKeep = 50000;
    if s==1
        op.MCMC.NDraws = 50000;
    else
        op.MCMC.NDraws = 100000;
    end
    model.mcmc(op.MCMC)
    save(sprintf('%s-mcmc-%.0f',specname,s))
    model.sim(op.sim,'Dist','PostDraws')
    save(specname)
    tt.stop(sprintf('mcmc%.0f',s))
    diary off
end

% ---------------------------------------------------------------------------
% SMC (planned, not yet implemented). Once DSGE.Model.smc exists, the staged
% MCMC block above can be replaced by a single self-tuning call, e.g.:
%
%   vcdiary(specname,'smc')
%   tt.start('smc')
%   op.SMC.NParticles = 4000;
%   op.SMC.NSeeds     = 3;     % convergence via independent replicate runs
%   model.smc(op.SMC)
%   save([specname,'-smc'])
%   model.sim(op.sim,'Dist','PostDraws')
%   save(specname)
%   tt.stop('smc')
%   diary off
%
% See doc/smc-design.md for the full design and rationale.
% ---------------------------------------------------------------------------

%% Finish up
delete(gcp)
tt.show
save(specname)
cd ..
