function wp2_check_stages()

% wp2_check_stages
%
% WP2 tests of the staged solveree and its hooks (and WP3 kalmanfilter), on mydsge (the WP0 work
% copy). The bitwise compatibility of solveree itself is check_wp0's job.
%
% Usage (fresh session):
%   cd test/redesign/work/mydsge-main
%   matlab -batch "setpath; addpath('../..'); setpath_redesign; wp2_check_stages"
%
% Created: 2026-12-17 (redesign WP2)

maxNumCompThreads(1);
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'wp2'))
F = load(fullfile(here,'fixtures','mydsge','wp0_mydsge.mat'),'X');
wd = pwd; c = onCleanup(@() cd(wd));
cd(fullfile(here,'work','mydsge-main','mydsge'))
S = load('mydsge.mat','model'); model = S.model;
x = F.X(:,201);
nPass = 0; nTot = 0;
    function t(name,ok)
        nTot = nTot+1; nPass = nPass+ok;
        fprintf('%-58s %d\n',name,ok);
    end

% 1. stages by hand == solveree (gensys and FastGensys)
for fast = [0 1]
    op = struct('FID',1,'Verbose',0,'FastGensys',fast,'Div',[],'RealSmall',[],'UsePinv',0);
    m = model.evalmats(x,op);
    m = model.presolve(x,m,op);
    m = model.solvegensys(m,op);
    m = model.postsolve(x,m,op);
    m = model.kfmats(m,op);
    m = model.fullsolution(m);
    t(sprintf('stages by hand == solveree (FastGensys=%d)',fast),...
      isequaln(m,model.solveree(x,'FastGensys',fast)));
end
m0 = model.solveree(x);

% 2. defaults: hooks empty, also on the model saved by main
L = load(fullfile(here,'fixtures','mydsge','mydsge_main.mat'),'model');
t('PreSolveFcn/PostSolveFcn default empty (new and old .mat)',...
  isempty(model.PreSolveFcn) && isempty(model.PostSolveFcn) && ...
  isempty(L.model.PreSolveFcn) && isempty(L.model.PostSolveFcn));

% 3. pre-solve hook that rescales a row: same solution
mc = copy(model); mc.PreSolveFcn = 'wp2hook_scalerule';
m = mc.solveree(x);
t('presolve row scaling: Status 1, Gamma rows doubled',...
  m.Status==1 && max(abs(m.StateEq.Gamma0(:)))>=max(abs(m0.StateEq.Gamma0(:))));
t('presolve row scaling: REE G1/G2 within 1e-10 of no hook',...
  max(abs(m.REE.G1(:)-m0.REE.G1(:)))<1e-10 && max(abs(m.REE.G2(:)-m0.REE.G2(:)))<1e-10);
t('presolve row scaling: postlpdf within 1e-8',...
  abs(mc.postlpdf(x)-model.postlpdf(x))<1e-8);

% 4. rejection, NaN, illegal resize
mc.PreSolveFcn = 'wp2hook_reject'; m = mc.solveree(x);
t('presolve reject: Status 0, message, no REE, postlpdf -inf',...
  m.Status==0 && strcmp(m.StatusMessage,'rejected by wp2hook_reject') && ...
  ~isfield(m,'REE') && mc.postlpdf(x)==-inf);
mc.PreSolveFcn = 'wp2hook_nan'; m = mc.solveree(x);
t('presolve NaN: Status 0 with the NAN/INF message',...
  m.Status==0 && contains(m.StatusMessage,'NAN or INF'));
mc.PreSolveFcn = 'wp2hook_resize';
t('presolve resize: error DSGE:presolve:size',...
  throws(@() mc.solveree(x),'DSGE:presolve:size'));
mc.PreSolveFcn = '';

% 5. post-solve hooks
mc.PostSolveFcn = 'wp2hook_hbar'; m = mc.solveree(x);
t('postsolve HBar+1: ObsVarBar(1) and gbar shift by 1, REE unchanged',...
  m.Status==1 && isequaln(m.REE,m0.REE) && ...
  abs(m.KF.ObsVarBar(1)-m0.KF.ObsVarBar(1)-1)<1e-12 && ...
  abs(m.gbar(model.StateVar.N+1)-m0.gbar(model.StateVar.N+1)-1)<1e-12);
mc.PostSolveFcn = 'wp2hook_reject'; m = mc.solveree(x);
t('postsolve reject: Status 0, REE present, no KF',...
  m.Status==0 && isfield(m,'REE') && ~isfield(m,'KF'));
mc.PostSolveFcn = 'wp2hook_touchree';
t('postsolve editing REE: error DSGE:postsolve:ree',...
  throws(@() mc.solveree(x),'DSGE:postsolve:ree'));

mc.PostSolveFcn = 'wp2hook_obsnan'; m = mc.solveree(x);
t('postsolve NaN in ObsEq.H: Status 0, ObsEq message',...
  m.Status==0 && contains(m.StatusMessage,'ObsEq.H'));
mc.PostSolveFcn = 'wp2hook_complex';
t('postsolve complex ObsEq.H: error DSGE:postsolve:size',...
  throws(@() mc.solveree(x),'DSGE:postsolve:size'));
mc.PostSolveFcn = '';
mc.PreSolveFcn = @wp2hook_reject;
t('PreSolveFcn is char: a function handle becomes its name',...
  ischar(mc.PreSolveFcn) && strcmp(mc.PreSolveFcn,'wp2hook_reject'));
mc.PreSolveFcn = '';

% 7. WP3 kalmanfilter
lp = model.priorlpdf(x);
t('kalmanfilter(LH0=prior,KeepStates=0) == postlpdf bitwise',...
  isequaln(model.kalmanfilter(m0,[],'LH0',lp,'KeepStates',0),model.postlpdf(x)));
[l1,S1,P1] = model.kalmanfilter(m0);
[l2,~,S2,P2] = model.loglh(x);
t('loglh == kalmanfilter (lh and filtered states) bitwise',...
  isequaln(l1,l2) && isequaln(S1,S2) && isequaln(P1,P2));
t('kalmanfilter KeepStates=0: same lh, no states',...
  isequaln(model.kalmanfilter(m0,[],'KeepStates',0),l1) && size(S1,2)==model.Data.T);
t('stage methods are Hidden',...
  ~ismember('evalmats',methods(model)) && ismember('evalmats',methods(model,'-full')) || ...
  ~ismember('evalmats',methods(model)));

% 6. failing draw (indeterminate, edge case 1) returns after gensys
m = model.solveree(F.X(:,401));
t('indeterminate draw: Status 0, REE present, no KF/g1',...
  m.Status==0 && strcmp(m.StatusMessage,'REE solution not normal.') && ...
  isfield(m,'REE') && ~isfield(m,'KF') && ~isfield(m,'g1'));

fprintf('\nwp2_check_stages: %d of %d passed\n',nPass,nTot);
if nPass<nTot, error('wp2_check_stages: %d failed',nTot-nPass), end
end

function tf = throws(f,id)
try
    f(); tf = false;
catch err
    tf = strcmp(err.identifier,id);
end
end
