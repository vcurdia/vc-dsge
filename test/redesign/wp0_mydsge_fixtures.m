function wp0_mydsge_fixtures()

% wp0_mydsge_fixtures
%
% WP0 of the redesign: reference outputs ("fixtures") for example/mydsge,
% generated with the MAIN code (~/matlab/vc-dsge on main). Later work
% packages must reproduce them (bitwise for postlpdf/loglh/solveree, 1e-10
% for perfectforesightree).
%
% Prerequisite: main's example/setupdsge.m and example/estimatedsge.m have
% been run in a scratch copy, test/redesign/work/mydsge-main/ (gitignored):
%   cp -r ~/matlab/vc-dsge/example test/redesign/work/mydsge-main
%   cd test/redesign/work/mydsge-main
%   matlab -batch "setupdsge; estimatedsge"
%
% Run (fresh session, MAIN path only, never setpath_redesign):
%   cd test/redesign/work/mydsge-main
%   matlab -batch "setpath; addpath('../..'); wp0_mydsge_fixtures"
%
% Output: test/redesign/fixtures/mydsge/ (wp0_mydsge.mat, mats_mydsge.m,
% the saved model mydsge.mat if small) and an entry in fixtures/MANIFEST.md.
%
% See also: doc/redesign-projections-regimes.md (section 7, WP0)
%
% Created: 2026-12-17 (redesign WP0)

%% Single-threaded: MKL results depend on the thread count, so all
% fixtures and compatibility checks run with one computational thread
% (parfor workers already do).
maxNumCompThreads(1);

%% Paths and checks
home = char(java.lang.System.getProperty('user.home'));
here = fileparts(mfilename('fullpath'));               % test/redesign
workDir = fullfile(here,'work','mydsge-main','mydsge');
outDir = fullfile(here,'fixtures','mydsge');
if ~isfolder(outDir), mkdir(outDir), end
mainDsge = fullfile(home,'matlab','vc-dsge');
w = which('DSGE.Model');
if ~startsWith(w,[mainDsge,filesep])
    error('wp0: DSGE.Model must come from main (%s), got %s',mainDsge,w)
end
w = which('perfectforesightree');
if ~startsWith(w,[mainDsge,filesep])
    error('wp0: perfectforesightree must come from main vc-dsge, got %s',w)
end
info = struct;
info.Created = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
info.MATLAB = version;
info.Repos = struct('Name',{},'Path',{},'Commit',{},'Dirty',{});
repoList = {'vc-dsge','vc-tools','sims'};
for j=1:numel(repoList)
    p = fullfile(home,'matlab',repoList{j});
    [s1,c] = system(sprintf('git -C "%s" rev-parse HEAD 2>/dev/null',p));
    [~,d] = system(sprintf('git -C "%s" status --porcelain 2>/dev/null',p));
    if s1~=0, c = 'not a git repo'; end
    info.Repos(j) = struct('Name',repoList{j},'Path',p,...
                           'Commit',strtrim(c),'Dirty',~isempty(strtrim(d)));
end
info.WhichDSGE = which('DSGE.Model');
info.WhichPFREE = which('perfectforesightree');
info.WhichKF = which('kf');
info.WhichGensys = which('gensysvb');

%% Load the main-estimated model
cd(workDir)
S = load('mydsge.mat','model');
model = S.model;
fprintf('Loaded %s (Param.N=%d, NEstimate=%d)\n',model.Name,...
        model.Param.N,model.Post.NEstimate);

%% Parameter draws (fixed seed)
rng(20261217,'twister')
nDraws = 200;
XPrior = model.priordraw(nDraws);
XPost = model.postdraw(nDraws);
% edge cases: draws that fail (indeterminate rule; outside prior support)
xBase = XPost(:,1);
iPhipi = find(strcmp(model.Param.Names,'phipi'));
iEta = find(strcmp(model.Param.Names,'eta'));
iSig = find(strcmp(model.Param.Names,'sigmai'));
XEdge = repmat(xBase,1,4);
XEdge(iPhipi,1) = 0.5;     % indeterminacy (Taylor principle violated)
XEdge(iPhipi,2) = 0.95;    % close to the determinacy boundary
XEdge(iEta,3) = 1.2;       % outside Beta support -> prior -inf
XEdge(iSig,4) = -0.1;      % negative std -> prior -inf
X = [XPrior,XPost,XEdge];
Set = [repmat({'prior'},1,nDraws),repmat({'post'},1,nDraws),...
       repmat({'edge'},1,size(XEdge,2))];
nX = size(X,2);

%% postlpdf, priorlpdf, loglh, solveree (both gensys options)
PostLPDF = nan(1,nX);
PriorLPDF = nan(1,nX);
LogLH = nan(1,nX);
Mats = cell(1,nX);
MatsFast = cell(1,nX);
for j=1:nX
    x = X(:,j);
    PostLPDF(j) = model.postlpdf(x);
    PriorLPDF(j) = model.priorlpdf(x);
    LogLH(j) = model.loglh(x);
    Mats{j} = model.solveree(x);
    MatsFast{j} = model.solveree(x,'FastGensys',1);
end
fprintf('postlpdf: %d finite of %d\n',sum(isfinite(PostLPDF)),nX);

%% Durbin-Koopman smoother (fixed seed per draw)
nDK = 5;
DK = struct('Draw',{},'Mean',{},'Seed',{});
for j=1:nDK
    mj = Mats{nDraws+j};
    seed = 1000+j;
    rng(seed,'twister')
    dDraw = dksmoother(mj,model.Data.Values,1);
    dMean = dksmoother(mj,model.Data.Values,0);
    DK(j) = struct('Draw',dDraw,'Mean',dMean,'Seed',seed);
end

%% IRFs (no plots), at the first 20 posterior draws
irfDir = fullfile(here,'work','mydsge-main','irf-wp0');
IRFOut = model.irf(XPost(:,1:20),'MakePlots',0,'PlotDir',[irfDir,filesep]);

%% perfectforesightree: interest-rate peg (ELB) case
PF = pfcase(model,XPost(:,1));

%% Save
cd(here)
save(fullfile(outDir,'wp0_mydsge.mat'),'info','X','Set','PostLPDF',...
     'PriorLPDF','LogLH','Mats','MatsFast','DK','IRFOut','PF','-v7')
copyfile(fullfile(workDir,'mats_mydsge.m'),fullfile(outDir,'mats_mydsge.m'))
d = dir(fullfile(workDir,'mydsge.mat'));
if d.bytes < 5e6
    copyfile(fullfile(workDir,'mydsge.mat'),fullfile(outDir,'mydsge_main.mat'))
end
fprintf('Saved fixtures in %s\n',outDir);
disp(info.Repos)
end

%% ------------------------------------------------------------------------
function PF = pfcase(model,x)
% Perfect foresight with an ELB regime: regime 1 is the model, regime 2
% replaces the policy rule by irlevel_t = 0, i.e. ir_t = -(ra+pistar)/400.
% Case A: a fixed regime sequence (peg for 6 periods) with a contemporaneous
% and an anticipated (news) shock. Case B: guess-and-verify ELB duration
% after a large demand shock, iterating on the shadow rate.

m = model.solveree(x);
if ~m.Status, error('pfcase: draw does not solve'), end
SE1 = m.StateEq;
nS = model.StateVar.N;
iIr = find(strcmp(model.StateVar.Names,'ir'));
iEi = find(strcmp(model.ShockVar.Names,'ei'));
iEd = find(strcmp(model.ShockVar.Names,'edelta'));
rowRule = find(SE1.Gamma2(:,iEi)~=0);
if numel(rowRule)~=1, error('pfcase: policy rule row not unique'), end
ra = x(strcmp(model.Param.Names,'ra'));
pistar = x(strcmp(model.Param.Names,'pistar'));
elb = -(ra+pistar)/400;                 % ir_t at irlevel = 0
SE2 = SE1;
SE2.Gamma0(rowRule,:) = 0; SE2.Gamma0(rowRule,iIr) = 1;
SE2.Gamma1(rowRule,:) = 0;
SE2.Gamma2(rowRule,:) = 0;
SE2.Gamma3(rowRule,:) = 0;
SE2.GammaBar(rowRule) = elb;
SE = [SE1,SE2];
REEend = m.REE;
nE = model.ShockVar.N;
T = 40;
PF.x = x; PF.StateEq = SE; PF.REEend = REEend; PF.elb = elb;
PF.rowRule = rowRule; PF.iIr = iIr;

% Case A: fixed sequence
regA = [2*ones(1,6),ones(1,T-6)];
shA = zeros(nE,12);
shA(iEd,1) = -2;     % contemporaneous demand shock
shA(iEi,3) = 1;      % anticipated policy shock at t=3
REEA = perfectforesightree(REEend,SE,regA,shA);
PF.A = struct('regidx',regA,'shocks',shA,'REE',REEA,...
              'z',pfpath(REEA,shA,nS,T));

% Case B: guess-and-verify (search a shock size that binds 3+ periods)
found = false;
for k = [2 5 10 20 40 80]
    for sgn = [-1 1]
        shB = zeros(nE,1); shB(iEd,1) = sgn*k;
        z = pfpath(perfectforesightree(REEend,SE,ones(1,T),shB),shB,nS,T);
        if sum(z(iIr,:)<elb) >= 3, found = true; break, end
    end
    if found, break, end
end
if ~found, error('pfcase: no shock size makes the ELB bind'), end
regB = ones(1,T);
regB(z(iIr,:)<elb) = 2;
nIter = 0;
while true
    nIter = nIter+1;
    REEB = perfectforesightree(REEend,SE,regB,shB);
    z = pfpath(REEB,shB,nS,T);
    shadow = shadowrate(SE1,rowRule,iIr,z,shB,nE,T);
    regNew = ones(1,T);
    regNew(shadow<elb) = 2;
    if isequal(regNew,regB) || nIter>=50, break, end
    regB = regNew;
end
PF.B = struct('k',sgn*k,'shocks',shB,'regidx',regB,'REE',REEB,'z',z,...
              'shadow',shadow,'nIter',nIter);
fprintf('pfcase B: shock %g, ELB periods %d, iterations %d\n',...
        sgn*k,sum(regB==2),nIter);
end

function z = pfpath(REE,shocks,nS,T)
% z_t = GBar_t + G1_t z_{t-1} + G2_t eps_t, z_0 = 0, eps_t = shocks(:,t)
z = zeros(nS,T);
zL = zeros(nS,1);
for t=1:T
    e = zeros(size(REE(t).G2,2),1);
    if t<=size(shocks,2), e = shocks(:,t); end
    z(:,t) = REE(t).GBar + REE(t).G1*zL + REE(t).G2*e;
    zL = z(:,t);
end
end

function s = shadowrate(SE1,r,iIr,z,shocks,nE,T)
% Rate implied by the unconstrained rule (row r of regime 1) along path z.
s = zeros(1,T);
zL = zeros(size(z,1),1);
for t=1:T
    e = zeros(nE,1);
    if t<=size(shocks,2), e = shocks(:,t); end
    res = SE1.Gamma0(r,:)*z(:,t) - SE1.GammaBar(r) - SE1.Gamma1(r,:)*zL ...
          - SE1.Gamma2(r,:)*e;
    s(t) = z(iIr,t) - res/SE1.Gamma0(r,iIr);
    zL = z(:,t);
end
end
