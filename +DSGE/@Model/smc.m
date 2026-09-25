function smc(obj,varargin)

% smc
%
% Sequential Monte Carlo (SMC) posterior sampler for DSGE models, following
% Herbst & Schorfheide (2014). A drop-in alternative to mcmc: it tempers a
% population of particles from the prior (phi=0) to the posterior (phi=1),
% self-tuning the RWMH mutation proposal at every stage, and produces the log
% marginal data density (log-MDD) as a by-product.
%
% It talks to the model only through postlpdf (via the ReturnParts split) /
% loglh / priorlpdf, exactly like mcmc talks to it through postlpdf. On
% completion it writes a redux file in the same format postdraw/sim('PostDraws')
% expect, so downstream simulation is unchanged.
%
% Usage:
%   model.smc                 % defaults
%   model.smc(op)             % op is a struct of options (see below)
%
% Options (op.*), with defaults:
%   NParticles      4000    number of particles (the main accuracy knob)
%   NPhi            []      [] = adaptive tempering; a positive integer forces a
%                           fixed schedule of NPhi stages, phi_n=(n/NPhi)^Lambda
%   Lambda          2       bend of the fixed schedule (ignored if adaptive)
%   ESSTargetTemper 0.95    adaptive: pick next phi so ESS = this * current ESS
%   ESSThreshResamp 0.5     resample when ESS < this * NParticles
%   NMHSteps        3       Metropolis steps per particle per stage
%   TargetAccept    0.25    target mutation acceptance (adapts the scale)
%   CTune           0.5     initial mutation scale multiplier
%   CTuneMin        0.1     floor on the scale multiplier
%   CTuneMax        2.0     ceiling on the scale multiplier
%   MixWeight       0.10    logistic step size for adaptive scale update
%   NBlocksPar      []      particle blocks for parfor ([]=NumWorkers or 1)
%   MaxStages       1000    hard cap on tempering stages (safety)
%   NSeeds          1       >1 => run NSeeds independent replicates for
%                           convergence assessment (see smcdiagnostics)
%   Seed            0       base rng seed
%   NDrawsRedux     10000   size of the redux sample written for sim/postdraw
%   Resume          0       (reserved) resume from a saved SMC state
%   Diagnostics     1       run smcdiagnostics at the end
%   Verbose         1
%
% Results are stored in obj.Post.SMCSample (see wiring below) and, for
% NSeeds==1, obj.Post moments (Mean/SD/Median/Prc05/Prc95/Var) and
% obj.Post.LogMgLikelihood are updated so the object behaves like after mcmc.
%
% See also:
% DSGE.Model, smcmutate, smcdiagnostics, mcmc, postlpdf, loglh, postdraw
%
% ...........................................................................
%
% Created: 2026-09-25 by Vasco Curdia
% Copyright 2026 Vasco Curdia


%% Options
op.NParticles = 4000;
op.NPhi = [];
op.Lambda = 2;
op.ESSTargetTemper = 0.95;
op.ESSThreshResamp = 0.5;
op.NMHSteps = 3;
op.TargetAccept = 0.25;
op.CTune = 0.5;
op.CTuneMin = 0.1;
op.CTuneMax = 2.0;
op.MixWeight = 0.10;
op.NBlocksPar = [];
op.MaxStages = 1000;
op.NSeeds = 1;
op.Seed = 0;
op.NDrawsRedux = 10000;
op.Resume = 0;
op.Diagnostics = 1;
op.Verbose = 1;
op = updateoptions(op,varargin{:});

tt = TimeTracker;
tt.start('smc')

%% Multiple independent seeded runs (convergence via replication)
if op.NSeeds>1
    seedRuns = cell(1,op.NSeeds);
    baseFn = sprintf('%s-smc',obj.Name);
    for jSeed=1:op.NSeeds
        if op.Verbose
            fprintf('\n==== SMC replicate %.0f of %.0f ====\n',jSeed,op.NSeeds);
        end
        opj = op;
        opj.NSeeds = 1;
        opj.Seed = op.Seed + jSeed - 1;
        opj.Diagnostics = 0;                 % diagnostics run once, across seeds
        opj.FileNameTag = sprintf('%s-seed%.0f',baseFn,jSeed);
        seedRuns{jSeed} = smcrun(obj,opj);
    end
    obj.Post.SMCSample.Seeds = seedRuns;
    obj.Post.SMCSample.NSeeds = op.NSeeds;
    % adopt the first seed's cloud as the object's canonical posterior
    smcfinalize(obj,seedRuns{1},op);
    if op.Diagnostics
        obj.smcdiagnostics(struct('Across',1));
    end
    tt.stop('smc'); tt.show
    return
end

%% Single run
op.FileNameTag = sprintf('%s-smc',obj.Name);
run = smcrun(obj,op);
obj.Post.SMCSample = run;
obj.Post.SMCSample.NSeeds = 1;
smcfinalize(obj,run,op);
if op.Diagnostics
    obj.smcdiagnostics(struct('Across',0));
end

tt.stop('smc'); tt.show

end


% =========================================================================
function run = smcrun(obj,op)
% One complete SMC run (single seed). Returns a struct with the final particle
% cloud, weights, and the per-stage diagnostic trace.

np = obj.Post.NEstimate;
pIdx = obj.Post.EstimateIdx;
N = op.NParticles;
rng(op.Seed);

%% parallel blocking
nBlocks = op.NBlocksPar;
if isempty(nBlocks)
    pp = gcp('nocreate');
    if isempty(pp), nBlocks = 1; else, nBlocks = pp.NumWorkers; end
end
nBlocks = max(1,min(nBlocks,N));
blocks = distributeblocks(N,nBlocks);

%% 1. Initialize particles from the prior
if op.Verbose, fprintf('Initializing %.0f particles from the prior...\n',N); end
xd = obj.priordraw(N);                 % Param.N x N (full vector, prior sample)
X = xd(pIdx,:);                        % estimated subset: np x N
loglik = zeros(1,N);
logprior = zeros(1,N);
opSolve = struct('Verbose',0);
parfor i=1:N
    xf = obj.expandparam(X(:,i));
    lpri = obj.priorlpdf(xf);
    if lpri==-inf
        logprior(i) = -inf;
        loglik(i) = -inf;
    else
        logprior(i) = lpri;
        loglik(i) = obj.loglh(xf,opSolve);
    end
end
% guard against non-finite likelihoods from the prior draws
badinit = ~isfinite(loglik);
if any(badinit)
    if op.Verbose
        fprintf('  %.0f prior particles had non-finite likelihood; resampling them.\n',...
                sum(badinit));
    end
    goodidx = find(~badinit);
    repl = goodidx(randi(numel(goodidx),1,sum(badinit)));
    X(:,badinit) = X(:,repl);
    loglik(badinit) = loglik(repl);
    logprior(badinit) = logprior(repl);
end

logW = -log(N)*ones(1,N);              % log normalized weights, uniform
phi = 0;
logMDD = 0;
cTune = op.CTune;

%% trace
tr.phi = [];
tr.ESS = [];
tr.ESSpre = [];
tr.Resampled = [];
tr.AcceptRate = [];
tr.CTune = [];
tr.UniqueFrac = [];
tr.logMDDinc = [];

adaptive = isempty(op.NPhi);
stage = 0;

%% 2-3. Tempering loop
while phi < 1 && stage < op.MaxStages
    stage = stage + 1;

    %% (a) choose next phi
    if adaptive
        phinew = choosephi(loglik,logW,phi,op.ESSTargetTemper);
    else
        phinew = min(1,((stage)/op.NPhi)^op.Lambda);
    end
    dphi = phinew - phi;

    %% (b) reweight + accumulate log-MDD increment
    lincr = dphi*loglik;                       % log incremental weights
    logwun = logW + lincr;                     % unnormalized log weights
    m = max(logwun);
    logMDDinc = m + log(sum(exp(logwun-m)));   % = log sum_i W_i exp(dphi*llik_i)
    logMDD = logMDD + logMDDinc;
    logW = logwun - logMDDinc;                 % renormalize
    ESSpre = 1/sum(exp(2*logW));

    %% (c) resample if degenerate
    resampled = 0;
    if ESSpre < op.ESSThreshResamp*N
        idx = systematicresample(logW);
        X = X(:,idx);
        loglik = loglik(idx);
        logprior = logprior(idx);
        logW = -log(N)*ones(1,N);
        resampled = 1;
    end

    %% (d) mutate: build proposal cov from weighted cloud, parfor over blocks
    W = exp(logW);
    mu = X*W';
    Xc = X - mu;
    Sig = (Xc.*W)*Xc';                          % weighted covariance
    Sig = 0.5*(Sig+Sig');                       % symmetrize
    Sig = Sig + 1e-10*eye(np);                  % jitter for PD
    [Cbase,pdflag] = chol(Sig,'lower');
    if pdflag~=0
        Cbase = chol(Sig + 1e-6*trace(Sig)/np*eye(np),'lower');
    end
    C = cTune*Cbase;

    inblk = cell(1,nBlocks);
    for b=1:nBlocks
        bi = blocks{b};
        inblk{b} = struct('Particles',X(:,bi),'LogLik',loglik(bi),...
                          'LogPrior',logprior(bi),'Phi',phinew,...
                          'CholJump',C,'NMHSteps',op.NMHSteps,...
                          'Seed',op.Seed*1000+stage*nBlocks+b);
    end
    outblk = cell(1,nBlocks);
    parfor b=1:nBlocks
        outblk{b} = obj.smcmutate(inblk{b});
    end
    nAccept = 0; nSteps = 0;
    for b=1:nBlocks
        bi = blocks{b};
        X(:,bi) = outblk{b}.Particles;
        loglik(bi) = outblk{b}.LogLik;
        logprior(bi) = outblk{b}.LogPrior;
        nAccept = nAccept + outblk{b}.NAccept;
        nSteps = nSteps + outblk{b}.NSteps;
    end
    acceptRate = nAccept/nSteps;

    %% (e) adapt the scale toward target acceptance (logistic-style update)
    cTune = cTune*exp(op.MixWeight*(acceptRate-op.TargetAccept)/op.TargetAccept);
    cTune = min(op.CTuneMax,max(op.CTuneMin,cTune));

    %% (f) advance + record
    phi = phinew;
    uniqueFrac = size(unique(X','rows'),1)/N;
    tr.phi(end+1) = phi;
    tr.ESS(end+1) = 1/sum(exp(2*logW));
    tr.ESSpre(end+1) = ESSpre;
    tr.Resampled(end+1) = resampled;
    tr.AcceptRate(end+1) = acceptRate;
    tr.CTune(end+1) = cTune;
    tr.UniqueFrac(end+1) = uniqueFrac;
    tr.logMDDinc(end+1) = logMDDinc;

    if op.Verbose
        fprintf(['stage %3.0f | phi=%.4f | ESSpre=%6.0f%s | acc=%4.1f%% | ',...
                 'c=%.3f | uniq=%4.1f%% | logMDD=%.3f\n'],...
                stage,phi,ESSpre,ternary(resampled,' [R]','    '),...
                acceptRate*100,cTune,uniqueFrac*100,logMDD);
    end
end

if phi<1 && op.Verbose
    fprintf('WARNING: reached MaxStages (%.0f) before phi=1 (phi=%.4f).\n',...
            op.MaxStages,phi);
end

%% pack run result
run.Particles = X;             % np x N, estimated-parameter space
run.LogWeights = logW;         % 1 x N normalized log weights
run.Weights = exp(logW);
run.LogLik = loglik;
run.LogPrior = logprior;
run.LogMDD = logMDD;
run.NParticles = N;
run.NStages = stage;
run.Phi = phi;
run.Trace = tr;
run.Seed = op.Seed;
run.EstimateIdx = pIdx;

%% save run state to disk (resume point / audit)
if isfield(op,'FileNameTag') && ~isempty(op.FileNameTag)
    fn = [op.FileNameTag,'-state'];
    run.FileName = fn;
    save(fn,'-struct','run');
    if op.Verbose, fprintf('Saved SMC state to: %s.mat\n',fn); end
end

end


% =========================================================================
function smcfinalize(obj,run,op)
% Update obj.Post moments + write the redux file so sim('PostDraws')/postdraw
% work, mirroring what analyzepost + mcmcredux do for the MCMC path.

pIdx = obj.Post.EstimateIdx;
X = run.Particles;             % np x N
W = run.Weights(:)';           % 1 x N normalized
N = run.NParticles;

%% resample to an equally-weighted redux sample (what postdraw expects)
nredux = min(op.NDrawsRedux,N);
idx = systematicresample(log(max(W,realmin)));
idx = idx(randperm(numel(idx),nredux));
Xr = X(:,idx);                 % np x nredux, equally weighted

%% weighted posterior moments (on the full weighted cloud)
mu = X*W';
Xc = X - mu;
Var = (Xc.*W)*Xc';
Var = 0.5*(Var+Var');
sd = sqrt(max(diag(Var),0));

% weighted quantiles per parameter
q = [0.05 0.5 0.95];
Q = zeros(np_local(obj),numel(q));
for k=1:size(X,1)
    Q(k,:) = wquantile(X(k,:),W,q);
end

%% write moments into Post (expand to full param vector where needed)
meanFull = obj.Param.Values;  meanFull(pIdx) = mu;
sdFull = zeros(obj.Param.N,1); sdFull(pIdx) = sd;
p05Full = obj.Param.Values;   p05Full(pIdx) = Q(:,1);
medFull = obj.Param.Values;   medFull(pIdx) = Q(:,2);
p95Full = obj.Param.Values;   p95Full(pIdx) = Q(:,3);

obj.Post.Mean = meanFull;
obj.Post.SD = sdFull;
obj.Post.Median = medFull;
obj.Post.Prc05 = p05Full;
obj.Post.Prc95 = p95Full;
VarFull = zeros(obj.Param.N);
VarFull(pIdx,pIdx) = Var;
obj.Post.Var = VarFull;
obj.Post.LogMgLikelihood = run.LogMDD;

%% check for a new mode among the particles
[llMax,iMax] = max(run.LogLik + run.LogPrior);
if llMax > obj.Post.ModeLPDF
    obj.Post.ModeLPDF = llMax;
    modeFull = obj.Param.Values; modeFull(pIdx) = X(:,iMax);
    obj.Post.Mode = modeFull;
end

%% write redux file (same schema as mcmcredux: N, Param [unexpanded], LPDF)
draws.N = nredux;
draws.Param = Xr;                         % postdraw expands via expandparam
draws.LPDF = run.LogLik(idx) + run.LogPrior(idx);
fn = sprintf('%s-smc-redux',obj.Name);
save(fn,'-struct','draws');
obj.Post.SMCSample.FileNameRedux = fn;
% so postdraw (which reads Post.MCMCSample.FileNameRedux) also works:
obj.Post.MCMCSample.FileNameRedux = fn;

if op.Verbose
    fprintf('Saved SMC redux (%.0f draws) to: %s.mat\n',nredux,fn);
    fprintf('log-MDD = %.4f\n',run.LogMDD);
end

end


% =========================================================================
% Local helpers
% =========================================================================

function phinew = choosephi(loglik,logW,phi,essTarget)
% Bisection on dphi in (0, 1-phi] so that ESS(new weights) = essTarget*ESS(now).
N = numel(loglik);
essNow = 1/sum(exp(2*logW));
target = essTarget*essNow;
essAt = @(dp) essofdphi(dp,loglik,logW);
% if going all the way to phi=1 still keeps ESS above target, jump to 1
if essAt(1-phi) >= target
    phinew = 1;
    return
end
lo = 0; hi = 1-phi;
for it=1:100
    mid = 0.5*(lo+hi);
    if essAt(mid) > target
        lo = mid;
    else
        hi = mid;
    end
    if hi-lo < 1e-8, break, end
end
phinew = phi + 0.5*(lo+hi);
phinew = min(1,phinew);
end

function ess = essofdphi(dp,loglik,logW)
lw = logW + dp*loglik;
m = max(lw);
lw = lw - (m + log(sum(exp(lw-m))));   % normalize
ess = 1/sum(exp(2*lw));
end

function idx = systematicresample(logW)
% Systematic resampling from normalized log-weights. Returns indices.
N = numel(logW);
w = exp(logW - max(logW));
w = w/sum(w);
c = cumsum(w);
u0 = rand/N;
u = u0 + (0:N-1)/N;
idx = zeros(1,N);
j = 1;
for i=1:N
    while u(i) > c(j) && j < N
        j = j+1;
    end
    idx(i) = j;
end
end

function blocks = distributeblocks(N,nBlocks)
% Split 1:N into nBlocks contiguous index blocks (near-equal sizes).
edges = round(linspace(0,N,nBlocks+1));
blocks = cell(1,nBlocks);
for b=1:nBlocks
    blocks{b} = (edges(b)+1):edges(b+1);
end
end

function q = wquantile(x,w,probs)
% Weighted quantiles of x with weights w (w need not be normalized).
[xs,ix] = sort(x(:)');
ws = w(ix);
cw = cumsum(ws);
cw = (cw - 0.5*ws)/sum(ws);   % midpoint rule
q = interp1(cw,xs,probs,'linear','extrap');
end

function n = np_local(obj)
n = obj.Post.NEstimate;
end

function s = ternary(cond,a,b)
if cond, s = a; else, s = b; end
end
