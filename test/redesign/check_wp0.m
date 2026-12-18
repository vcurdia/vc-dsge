function R = check_wp0(varargin)

% check_wp0
%
% Compatibility check of the code on the path against the WP0 fixtures
% (test/redesign/fixtures/, see MANIFEST.md). Recomputes everything
% single-threaded and compares:
%   - postlpdf, priorlpdf, loglh, solveree (gensys and FastGensys),
%     dksmoother, irf: BITWISE;
%   - perfectforesightree (mydsge ELB cases A and B): max abs diff <= PFTol,
%     and the guess-and-verify regime sequence must be identical;
%   - the model saved by main (mydsge_main.mat) loads and solves.
% The sim-scenarios ELB fixture is checked by check_wp0_simscen (separate
% session, because makesim starts with "clear all").
%
% Usage (fresh session):
%   cd test/redesign/work/mydsge-main
%   matlab -batch "setpath; addpath('../..'); setpath_redesign; check_wp0"
% Against main itself (sanity check of the fixtures), skip setpath_redesign.
% For another worktree: setpath_redesign('/path/to/worktree').
%
% Options: 'Only' ({'mydsge','ppr'}), 'PFTol' (1e-10), 'NWorkers' (6).
% Returns a struct array (Name, Pass, Detail); errors at the end if any
% check fails, so a batch run exits non-zero.
%
% Needs the gitignored work/ folder built in WP0 (estimated mydsge, the
% regenerated perceived-policy-rule spec) on this machine.
%
% Created: 2026-12-17 (redesign WP0)

op.Only = {'mydsge','ppr'};
op.PFTol = 1e-10;
op.NWorkers = 6;
op.Error = 1;
for j=1:2:numel(varargin), op.(varargin{j}) = varargin{j+1}; end

maxNumCompThreads(1);     % bitwise needs one thread (MANIFEST.md)
here = fileparts(mfilename('fullpath'));
wd = pwd; cleanup = onCleanup(@() cd(wd));
R = struct('Name',{},'Pass',{},'Detail',{});
fprintf('check_wp0: DSGE.Model = %s\n',which('DSGE.Model'));
fprintf('check_wp0: perfectforesightree = %s\n',which('perfectforesightree'));

if ismember('mydsge',op.Only), R = [R, checkmydsge(here,op)]; end
if ismember('ppr',op.Only), R = [R, checkppr(here,op)]; end

fprintf('\n%-34s %-5s %s\n','check','pass','detail');
for k=1:numel(R)
    fprintf('%-34s %-5d %s\n',R(k).Name,R(k).Pass,R(k).Detail);
end
nFail = sum(~[R.Pass]);
fprintf('\ncheck_wp0: %d of %d checks passed\n',numel(R)-nFail,numel(R));
if nFail>0 && op.Error
    error('check_wp0: %d check(s) failed',nFail)
end
end

%% ------------------------------------------------------------------------
function R = checkmydsge(here,op)
F = load(fullfile(here,'fixtures','mydsge','wp0_mydsge.mat'));
cd(fullfile(here,'work','mydsge-main','mydsge'))
S = load('mydsge.mat','model'); model = S.model;
nX = size(F.X,2);
bad = struct('post',[],'prior',[],'lh',[],'mats',[],'fast',[]);
for j=1:nX
    x = F.X(:,j);
    if ~isequaln(model.postlpdf(x),F.PostLPDF(j)), bad.post(end+1) = j; end
    if ~isequaln(model.priorlpdf(x),F.PriorLPDF(j)), bad.prior(end+1) = j; end
    if ~isequaln(model.loglh(x),F.LogLH(j)), bad.lh(end+1) = j; end
    if ~sameval(model.solveree(x),F.Mats{j}), bad.mats(end+1) = j; end
    if ~sameval(model.solveree(x,'FastGensys',1),F.MatsFast{j}), bad.fast(end+1) = j; end
end
R = [res('mydsge postlpdf',bad.post,nX), res('mydsge priorlpdf',bad.prior,nX),...
     res('mydsge loglh',bad.lh,nX), res('mydsge solveree',bad.mats,nX),...
     res('mydsge solveree FastGensys',bad.fast,nX)];
% dksmoother
b = [];
for k=1:numel(F.DK)
    mk = model.solveree(F.X(:,200+k));
    rng(F.DK(k).Seed,'twister')
    d1 = dksmoother(mk,model.Data.Values,1);
    d0 = dksmoother(mk,model.Data.Values,0);
    if ~(sameval(d1,F.DK(k).Draw) && sameval(d0,F.DK(k).Mean)), b(end+1) = k; end %#ok<AGROW>
end
R(end+1) = res('mydsge dksmoother',b,numel(F.DK));
% irf
irfDir = fullfile(here,'work','mydsge-main','irf-check');
I = model.irf(F.X(:,201:220),'MakePlots',0,'PlotDir',[irfDir,filesep]);
R(end+1) = struct('Name','mydsge irf','Pass',sameval(I,F.IRFOut),'Detail','20 draws');
% perfectforesightree
PF = wp0_pfcase(model,F.PF.x);
dA = maxdiffree(PF.A.REE,F.PF.A.REE); dB = maxdiffree(PF.B.REE,F.PF.B.REE);
dz = max([max(abs(PF.A.z(:)-F.PF.A.z(:))),max(abs(PF.B.z(:)-F.PF.B.z(:)))]);
okPF = dA<=op.PFTol && dB<=op.PFTol && dz<=op.PFTol && isequal(PF.B.regidx,F.PF.B.regidx);
R(end+1) = struct('Name','mydsge perfectforesightree','Pass',okPF,'Detail',...
    sprintf('max|dREE| A %.2g B %.2g, max|dz| %.2g, regidx same %d, bitwise %d',...
            dA,dB,dz,isequal(PF.B.regidx,F.PF.B.regidx),dA==0&&dB==0&&dz==0));
% the model object saved by main loads and solves as the work copy does
try
    L = load(fullfile(here,'fixtures','mydsge','mydsge_main.mat'),'model');
    ok = isa(L.model,'DSGE.Model') && ...
         sameval(L.model.solveree(L.model.Param.Values),model.solveree(model.Param.Values));
    msg = 'loads, solveree at Param.Values bitwise';
catch err
    ok = false; msg = err.message;
end
R(end+1) = struct('Name','mydsge old .mat loads','Pass',ok,'Detail',msg);
end

%% ------------------------------------------------------------------------
function R = checkppr(here,op)
F = load(fullfile(here,'fixtures','ppr','wp0_ppr.mat'));
spec = F.info.Spec;
resDir = fullfile(char(java.lang.System.getProperty('user.home')),...
                  'unrestricted','perceived-policy-rule','estimation-results');
specDir = fullfile(here,'work','ppr','estimation',spec);
S = load(fullfile(resDir,[spec,'.mat']),'model'); model = S.model;
addpath(specDir); cd(specDir)
X = F.X; nX = size(X,2);
okPost = false(1,nX); okPrior = okPost; okLH = okPost; okH = okPost; okHF = okPost;
pool = gcp('nocreate');
if isempty(pool)
    c = parcluster('Processes'); c.NumWorkers = op.NWorkers;
    pool = c.parpool(op.NWorkers); %#ok<NASGU>
end
PostLPDF = F.PostLPDF; PriorLPDF = F.PriorLPDF; LogLH = F.LogLH;
Hash = F.Hash; HashFast = F.HashFast;
parfor j=1:nX
    x = X(:,j);
    okPost(j) = isequaln(model.postlpdf(x),PostLPDF(j));
    okPrior(j) = isequaln(model.priorlpdf(x),PriorLPDF(j));
    okLH(j) = isequaln(model.loglh(x),LogLH(j));
    okH(j) = strcmp(wp0_matshash(model.solveree(x)),Hash{j});
    okHF(j) = strcmp(wp0_matshash(model.solveree(x,'FastGensys',1)),HashFast{j});
end
R = [res('ppr postlpdf',find(~okPost),nX), res('ppr priorlpdf',find(~okPrior),nX),...
     res('ppr loglh',find(~okLH),nX), res('ppr solveree (hash)',find(~okH),nX),...
     res('ppr solveree FastGensys (hash)',find(~okHF),nX)];
% full Mats for the kept draws (client, single-threaded)
b = [];
for k=1:numel(F.keep)
    if ~sameval(model.solveree(X(:,F.keep(k))),F.MatsKeep{k}), b(end+1) = k; end %#ok<AGROW>
end
R(end+1) = res('ppr solveree (full, kept)',b,numel(F.keep));
b = [];
for k=1:numel(F.DK)
    mk = model.solveree(X(:,F.DK(k).Index));
    rng(F.DK(k).Seed,'twister')
    d1 = dksmoother(mk,model.Data.Values,1);
    d0 = dksmoother(mk,model.Data.Values,0);
    if ~(sameval(d1,F.DK(k).Draw) && sameval(d0,F.DK(k).Mean)), b(end+1) = k; end %#ok<AGROW>
end
R(end+1) = res('ppr dksmoother',b,numel(F.DK));
iPost = find(strcmp(F.Set,'post'));
irfDir = fullfile(here,'work','ppr','irf-check');
I = model.irf(X(:,iPost(1:5)),'MakePlots',0,'PlotDir',[irfDir,filesep]);
R(end+1) = struct('Name','ppr irf','Pass',sameval(I,F.IRFOut),'Detail','5 draws');
end

%% ------------------------------------------------------------------------
function r = res(name,bad,n)
if isempty(bad)
    d = sprintf('%d/%d bitwise',n,n);
else
    d = sprintf('%d/%d differ, first: %s',numel(bad),n,mat2str(bad(1:min(5,end))));
end
r = struct('Name',name,'Pass',isempty(bad),'Detail',d);
end

function tf = sameval(a,b)
% Bitwise equality of numeric/logical/char content, recursing into structs
% and cells. Objects (e.g. DSGE.Var handles) are skipped; function handles
% compare by name.
if isstruct(a) || isstruct(b)
    if ~(isstruct(a) && isstruct(b)) || ~isequal(size(a),size(b)), tf = false; return, end
    fa = sort(fieldnames(a)); fb = sort(fieldnames(b));
    if ~isequal(fa,fb), tf = false; return, end
    for i=1:numel(a)
        for k=1:numel(fa)
            if ~sameval(a(i).(fa{k}),b(i).(fa{k})), tf = false; return, end
        end
    end
    tf = true;
elseif iscell(a) || iscell(b)
    if ~(iscell(a) && iscell(b)) || ~isequal(size(a),size(b)), tf = false; return, end
    for i=1:numel(a)
        if ~sameval(a{i},b{i}), tf = false; return, end
    end
    tf = true;
elseif isa(a,'function_handle') || isa(b,'function_handle')
    tf = isa(a,'function_handle') && isa(b,'function_handle') && ...
         strcmp(func2str(a),func2str(b));
elseif isobject(a) || isobject(b)
    tf = true;
else
    tf = isequaln(a,b) && strcmp(class(a),class(b));
end
end

function d = maxdiffree(A,B)
d = 0;
if numel(A)~=numel(B), d = inf; return, end
f = {'GBar','G1','G2'};
for t=1:numel(A)
    for k=1:3
        a = A(t).(f{k}); b = B(t).(f{k});
        if ~isequal(size(a),size(b)), d = inf; return, end
        if ~isempty(a), d = max(d,max(abs(a(:)-b(:)))); end
    end
end
end
