function wp0_ppr_fixtures()

% wp0_ppr_fixtures
%
% WP0 of the redesign: reference outputs for perceived-policy-rule spec
% nk1yjtbl-rn5yHLW-cpih-rf4SEP-pfSPFCPI-he-1987q1-2019q4, generated with
% the MAIN code. The estimated model (with data and posterior) comes from
% the project's estimation-results/ (estimated on the HPC, Sep 2026). Its
% mats file is not on this machine, so it is regenerated with main's
% genmats from a scratch copy of the project's estimation setup:
%   W=test/redesign/work/ppr; mkdir -p $W/estimation
%   cp -r ~/unrestricted/perceived-policy-rule/data $W/
%   cp ~/unrestricted/perceived-policy-rule/estimation/{setpath,estmodel}.m $W/estimation/
%   git -C ~/unrestricted/perceived-policy-rule show \
%       7f90af3:estimation/setupnkp1yjointbl.m > $W/estimation/setupnkp1yjointbl.m
%   (in that copy: model.initializeprior -> model.initializeprior('NDraws',100))
%   cd $W/estimation && matlab -batch "setupnkp1yjointbl"      (~30 s)
% The setup MUST be the version the spec was estimated with (7f90af3,
% 2026-09-25): the current one (55b35cc, 2026-12-16, rn5y/rn5yp fix) builds
% a different model. The small prior sample does not affect mats.
% Check 0 below verifies the regenerated mats reproduces the HPC setup:
% the structural matrices must be bitwise equal; the gensys solution may
% differ at ~1e-15 (different machine).
%
% Run (fresh session, MAIN path only, never setpath_redesign):
%   cd test/redesign/work/ppr/estimation
%   matlab -batch "setpath; addpath('../../..'); wp0_ppr_fixtures"
%
% Output: test/redesign/fixtures/ppr/ (committed, small) and
% test/redesign/work/ppr/wp0_ppr_full.mat (all Mats, not committed).
%
% Bitwise checks on the large Mats use SHA-256 hashes of the raw bytes
% (wp0_matshash.m); full Mats are kept for 20 draws.
%
% Created: 2026-12-17 (redesign WP0)

%% Single-threaded: MKL results depend on the thread count, so all
% fixtures and compatibility checks run with one computational thread
% (parfor workers already do).
maxNumCompThreads(1);

%% Paths and checks
home = char(java.lang.System.getProperty('user.home'));
here = fileparts(mfilename('fullpath'));               % test/redesign
spec = 'nk1yjtbl-rn5yHLW-cpih-rf4SEP-pfSPFCPI-he-1987q1-2019q4';
proj = fullfile(home,'unrestricted','perceived-policy-rule');
resDir = fullfile(proj,'estimation-results');
specDir = fullfile(here,'work','ppr','estimation',spec);  % regenerated
outDir = fullfile(here,'fixtures','ppr');
if ~isfolder(outDir), mkdir(outDir), end
mainDsge = fullfile(home,'matlab','vc-dsge');
if ~startsWith(which('DSGE.Model'),[mainDsge,filesep])
    error('wp0: DSGE.Model must come from main, got %s',which('DSGE.Model'))
end
info = struct;
info.Created = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
info.MATLAB = version;
info.Spec = spec;
repoList = {fullfile(home,'matlab','vc-dsge'),fullfile(home,'matlab','vc-tools'),...
            fullfile(home,'matlab','sims'),proj};
info.Repos = struct('Path',{},'Commit',{},'Dirty',{});
for j=1:numel(repoList)
    [~,c] = system(sprintf('git -C "%s" rev-parse HEAD',repoList{j}));
    [~,d] = system(sprintf('git -C "%s" status --porcelain',repoList{j}));
    info.Repos(j) = struct('Path',repoList{j},'Commit',strtrim(c),...
                           'Dirty',~isempty(strtrim(d)));
end
info.WhichDSGE = which('DSGE.Model');
info.WhichKF = which('kf');
info.WhichGensys = which('gensysvb');

%% Load the HPC-estimated model; use the regenerated mats file
S = load(fullfile(resDir,[spec,'.mat']),'model','mats');
model = S.model;
addpath(specDir)
cd(specDir)
info.WhichMats = which(func2str(model.mats));
if ~startsWith(info.WhichMats,specDir)
    error('wp0: mats function not found in %s',specDir)
end
fprintf('Loaded %s (Param.N=%d, NEstimate=%d, StateVar.N=%d, T=%d)\n',...
        model.Name,model.Param.N,model.Post.NEstimate,model.StateVar.N,...
        model.Data.T);

%% Check 0: regenerated mats + main solveree reproduce the HPC setup Mats
m0 = model.solveree(model.Param.Values);
Check0 = struct;
Check0.StructEqual = isequaln(m0.StateEq,S.mats.StateEq) && ...
    isequaln(m0.ObsEq,S.mats.ObsEq) && isequaln(m0.AuxEq,S.mats.AuxEq);
Check0.REEEqual = isequaln(m0.REE,S.mats.REE);
Check0.MaxDiffG1 = max(abs(m0.REE.G1(:)-S.mats.REE.G1(:)));
fprintf(['Check 0 (regenerated mats vs HPC setup): structural matrices ',...
         'equal=%d, REE equal=%d, max|dG1|=%g\n'],...
        Check0.StructEqual,Check0.REEEqual,Check0.MaxDiffG1);
if ~Check0.StructEqual
    error('wp0: regenerated mats does not reproduce the estimated model')
end
fReg = which(func2str(model.mats));

%% Parameter draws (fixed seed)
% Prior sample: 1000 draws (not the 10000 default; enough for 200 picks),
% made on a COPY so the estimated model's Prior.LPDFCorrection (which
% makepriorsample resets) is untouched. In the parallel pool.
c = parcluster('Processes'); c.NumWorkers = 6; pool = c.parpool(6);
mPrior = copy(model);
mPrior.makepriorsample('NDraws',1000);
rng(20261217,'twister')
nDraws = 200;
XPrior = mPrior.priordraw(nDraws);
info.PriorSample = rmfield(mPrior.Prior.Sample,{'Param','AuxParam'});
R = load(fullfile(resDir,[spec,'-mcmc-redux.mat']));
XPost = model.expandparam(R.Param(:,randi(R.N,1,nDraws)));
X = [model.Param.Values,XPrior,XPost];
Set = [{'values'},repmat({'prior'},1,nDraws),repmat({'post'},1,nDraws)];
nX = size(X,2);

%% Evaluate (parfor: each evaluation is deterministic)
PostLPDF = nan(1,nX); PriorLPDF = nan(1,nX); LogLH = nan(1,nX);
Status = nan(1,nX); StatusFast = nan(1,nX);
Hash = cell(1,nX); HashFast = cell(1,nX);
Mats = cell(1,nX); MatsFast = cell(1,nX);
parfor j=1:nX
    x = X(:,j);
    PostLPDF(j) = model.postlpdf(x);
    PriorLPDF(j) = model.priorlpdf(x);
    LogLH(j) = model.loglh(x);
    mj = model.solveree(x);
    mf = model.solveree(x,'FastGensys',1);
    Status(j) = mj.Status; StatusFast(j) = mf.Status;
    Hash{j} = wp0_matshash(mj); HashFast{j} = wp0_matshash(mf);
    Mats{j} = mj; MatsFast{j} = mf;
end
delete(pool)
fprintf('postlpdf finite: %d of %d\n',sum(isfinite(PostLPDF)),nX);

%% dksmoother (3 posterior draws) and IRFs (5 posterior draws)
iPost = find(strcmp(Set,'post'));
DK = struct('Draw',{},'Mean',{},'Seed',{},'Index',{});
for k=1:3
    j = iPost(k);
    seed = 1000+k;
    rng(seed,'twister')
    dDraw = dksmoother(Mats{j},model.Data.Values,1);
    dMean = dksmoother(Mats{j},model.Data.Values,0);
    DK(k) = struct('Draw',dDraw,'Mean',dMean,'Seed',seed,'Index',j);
end
irfDir = fullfile(here,'work','ppr','irf-wp0');
IRFOut = model.irf(X(:,iPost(1:5)),'MakePlots',0,'PlotDir',[irfDir,filesep]);

%% Save: full (work, uncommitted) and small (fixtures, committed)
cd(here)
save(fullfile(here,'work','ppr','wp0_ppr_full.mat'),'info','X','Set',...
     'Mats','MatsFast','-v7.3')
keep = [1,find(strcmp(Set,'prior'),10),iPost(1:9)];
MatsKeep = Mats(keep); MatsFastKeep = MatsFast(keep);
save(fullfile(outDir,'wp0_ppr.mat'),'info','Check0','X','Set','PostLPDF',...
     'PriorLPDF','LogLH','Status','StatusFast','Hash','HashFast','keep',...
     'MatsKeep','MatsFastKeep','DK','IRFOut','-v7')
copyfile(fReg,outDir)
fprintf('Saved fixtures in %s\n',outDir);
end

