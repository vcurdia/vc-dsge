function R = wp1_check_pfree(varargin)

% wp1_check_pfree
%
% WP1 check of perfectforesightree (on the path) against the reference
% perfectforesightree_old (vc-tools), on random cases:
%   - mydsge ELB setup (fixtures/mydsge/wp0_mydsge.mat, PF.StateEq/REEend);
%   - the sim-scenarios models (opt, rulenorn, rulern) and every call of
%     the WP0 sim-scenarios ELB run, captured by wp1_capture_simscen
%     (work/wp1_simscen_calls.mat; run wp1_capture_simscen first, in a
%     fresh session).
% Random regime sequences (several ELB spells, terminal regime 1 or 2),
% with and without anticipated shocks, shock horizons 1..T. Checks:
%   1. new (defaults) vs old: max abs diff of GBar/G1/G2 <= Tol (1e-10).
%      Where this fails (sim-scenarios models, rcond of the period systems
%      down to 1e-8), the check passes only if, on the worst case, the vpa
%      check (1b) shows the difference is the OLD code's error: new error
%      <= Tol and old error >= half the new-old difference;
%   1b. accuracy vs a 34-digit vpa recursion on the same double inputs
%      (per model the case with the largest new-vs-old difference and 2
%      random ones, the mydsge WP0 cases A/B, the last captured call per
%      sim-scenarios policy and the worst captured call): new <= Tol;
%   2. new with SkipTerminal=0 vs old (LU only), reported;
%   3. new with RcondTol=Inf, SkipTerminal=0 (pinv everywhere) vs old:
%      bitwise (checks the eval-free recursion itself);
%   4. cache, regime change: change regidx(1:k), call with the cache of the
%      first call, compare with a fresh call: bitwise;
%   5. cache, shocks change (constant split): same regidx, new shocks,
%      compare with a fresh call: bitwise;
%   6. ELB loop of the captured sim-scenarios calls, chaining the cache:
%      bitwise equal to the uncached calls; and every captured call vs old
%      as in 1;
%   7. near-singular systems (a regime with a duplicated row): pinv
%      fallback is used and the result equals old to Tol (OldTol, 1e-8, for
%      the ill-conditioned sim-scenarios models, whose other periods carry
%      the old code's rounding error; no vpa reference for singular
%      systems).
%
% Usage (fresh session, from any folder):
%   matlab -batch "addpath('<repo>/test/redesign'); setpath_redesign('<repo>'); wp1_check_pfree"
% (setpath_redesign also puts vc-tools-redesign, with perfectforesightree_old,
% on the path.) Options: 'NCases' (200 per model), 'Tol' (1e-10),
% 'OldTol' (1e-8), 'NVpa' (2 random vpa cases per model), 'NWorkers' (6).
% Errors at the end if a check fails. Takes about 2-3 minutes (6 workers).
%
% Created: 2026-12-17 (redesign WP1)

op.NCases = 200;
op.Tol = 1e-10;
op.OldTol = 1e-8;
op.NVpa = 2;
op.NWorkers = 6;
for j=1:2:numel(varargin), op.(varargin{j}) = varargin{j+1}; end
maxNumCompThreads(1);
here = fileparts(mfilename('fullpath'));
fprintf('wp1_check_pfree: perfectforesightree = %s\n',which('perfectforesightree'));
fprintf('wp1_check_pfree: perfectforesightree_old = %s\n',which('perfectforesightree_old'));
if isempty(which('perfectforesightree_old'))
    error('wp1_check_pfree: perfectforesightree_old not on the path')
end

%% Models
P = load(fullfile(here,'fixtures','mydsge','wp0_mydsge.mat'),'PF'); P = P.PF;
M = struct('Name','mydsge','StateEq',P.StateEq,'REEend',P.REEend,'tol',[]);
callFile = fullfile(here,'work','wp1_simscen_calls.mat');
if ~isfile(callFile)
    error('wp1_check_pfree: run wp1_capture_simscen first (fresh session)')
end
Calls = load(callFile); Calls = Calls.C;
iModel = zeros(1,numel(Calls));
for j=1:numel(Calls)
    for m=2:numel(M)
        if isequal(M(m).StateEq,Calls(j).StateEq) && isequal(M(m).REEend,Calls(j).REEend)
            iModel(j) = m; break
        end
    end
    if iModel(j)==0
        M(end+1) = struct('Name',sprintf('simscen%d',numel(M)),...
            'StateEq',Calls(j).StateEq,'REEend',Calls(j).REEend,'tol',[]); %#ok<AGROW>
        iModel(j) = numel(M);
    end
end
for m=1:numel(M)
    fprintf('model %-9s n=%3d nE=%2d\n',M(m).Name,size(M(m).StateEq(1).Gamma0,1),...
            size(M(m).StateEq(1).Gamma2,2));
end

%% Random cases
Case = struct('m',{},'regidx',{},'shocks',{},'regidx2',{},'shocks2',{});
rng(20261217,'twister');
for m=1:numel(M)
    nE = size(M(m).StateEq(1).Gamma2,2);
    for j=1:op.NCases
        if m==1, Tset = [10 40 60]; else, Tset = [40 96]; end
        T = Tset(randi(numel(Tset)));
        reg = randreg(T);
        if rand<0.25 && m>1, reg(end) = 1; end
        typ = mod(j,4);           % 0 none, 1 short, 2 = T, 3 sparse
        sh = [];
        if typ==1
            sh = 0.5*randn(nE,randi(T));
        elseif typ==2
            sh = 0.5*randn(nE,T);
        elseif typ==3
            sh = zeros(nE,randi(T));
            sh(randi(nE),randi(size(sh,2))) = randn;
        end
        k = randi(T);
        reg2 = reg; reg2(1:k) = randreg(k);
        sh2 = 0.5*randn(nE,randi(T));
        Case(end+1) = struct('m',m,'regidx',reg,'shocks',sh,...
            'regidx2',reg2,'shocks2',sh2); %#ok<AGROW>
    end
end
nC = numel(Case);
fprintf('%d random cases\n',nC);

pool = gcp('nocreate');
if isempty(pool), pool = parpool(parcluster('Processes'),op.NWorkers); end %#ok<NASGU>
D = zeros(nC,5);   % default, noskip, pinv, cache-reg, cache-shock
Bw = false(nC,3);  % pinv bitwise, cache-reg bitwise, cache-shock bitwise
Info = cell(nC,1);
parfor j=1:nC
    maxNumCompThreads(1);
    c = Case(j); mm = M(c.m);
    Ro = perfectforesightree_old(mm.REEend,mm.StateEq,c.regidx,c.shocks);
    [Rn,Cn] = perfectforesightree(mm.REEend,mm.StateEq,c.regidx,c.shocks);
    Rs = perfectforesightree(mm.REEend,mm.StateEq,c.regidx,c.shocks,'SkipTerminal',0);
    Rp = perfectforesightree(mm.REEend,mm.StateEq,c.regidx,c.shocks,...
                             'SkipTerminal',0,'RcondTol',inf);
    % cache: regime change in 1:k
    Rc = perfectforesightree(mm.REEend,mm.StateEq,c.regidx2,c.shocks,'Cache',Cn);
    Rf = perfectforesightree(mm.REEend,mm.StateEq,c.regidx2,c.shocks);
    % cache: new shocks, same regimes (constant split)
    Rc2 = perfectforesightree(mm.REEend,mm.StateEq,c.regidx,c.shocks2,'Cache',Cn);
    Rf2 = perfectforesightree(mm.REEend,mm.StateEq,c.regidx,c.shocks2);
    D(j,:) = [maxdiff(Rn,Ro),maxdiff(Rs,Ro),maxdiff(Rp,Ro),maxdiff(Rc,Rf),maxdiff(Rc2,Rf2)];
    Bw(j,:) = [isequaln(Rp,Ro),isequaln(Rc,Rf),isequaln(Rc2,Rf2)];
    Info{j} = Cn.Info;
end

R = struct('Name',{},'Pass',{},'Detail',{});
for m=1:numel(M)
    s = [Case.m]==m;
    nSkip = cellfun(@(x) x.NSkip,Info(s)); nPinv = cellfun(@(x) x.NPinv,Info(s));
    minRc = min(cellfun(@(x) min(x.Rcond,[],'omitnan'),Info(s)));
    fprintf('\n%s (%d cases): skipped periods %d, pinv periods %d, min rcond %.3g\n',...
            M(m).Name,nnz(s),sum(nSkip),sum(nPinv),minRc);
    tolm = op.Tol; if minRc<1e-5, tolm = op.OldTol; end
    M(m).tol = tolm;
    R(end+1) = rec(sprintf('%s new vs old',M(m).Name),max(D(s,1))<=op.Tol,...
                   sprintf('max %.3g',max(D(s,1))));
    idxR(m) = numel(R); %#ok<AGROW>
    fprintf('  new vs old, SkipTerminal=0 (info): max %.3g\n',max(D(s,2)));
    R(end+1) = rec(sprintf('%s pinv path vs old bitwise',M(m).Name),all(Bw(s,1)),...
                   sprintf('%d/%d bitwise, max %.3g',nnz(Bw(s,1)),nnz(s),max(D(s,3))));
    R(end+1) = rec(sprintf('%s cache regidx(1:k) bitwise',M(m).Name),all(Bw(s,2)),...
                   sprintf('%d/%d bitwise, max %.3g',nnz(Bw(s,2)),nnz(s),max(D(s,4))));
    R(end+1) = rec(sprintf('%s cache new shocks bitwise',M(m).Name),all(Bw(s,3)),...
                   sprintf('%d/%d bitwise, max %.3g',nnz(Bw(s,3)),nnz(s),max(D(s,5))));
end

%% Captured sim-scenarios calls: as-is, and as one cached ELB loop per model
dOld = zeros(1,numel(Calls)); bwCache = true; Cc = [];
nReuse = 0; nTot = 0;
for j=1:numel(Calls)
    c = Calls(j);
    Ro = perfectforesightree_old(c.REEend,c.StateEq,c.regidx,c.shocks);
    Rn = perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks);
    [Rc,Cc] = perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks,'Cache',Cc);
    dOld(j) = maxdiff(Rn,Ro);
    bwCache = bwCache && isequaln(Rc,Rn);
    nReuse = nReuse+Cc.Info.NReuse; nTot = nTot+numel(c.regidx);
end
R(end+1) = rec('simscen captured calls new vs old',max(dOld)<=op.Tol,...
               sprintf('%d calls, max %.3g',numel(Calls),max(dOld)));
idxRc = numel(R);
R(end+1) = rec('simscen ELB loop with cache bitwise',bwCache,...
               sprintf('%d of %d periods reused',nReuse,nTot));

%% Near-singular: regime 3 = regime 1 with a backward row duplicated
dS = zeros(1,numel(M)); nP = dS; bS = true;
for m=1:numel(M)
    SE = M(m).StateEq;
    S3 = SE(1);
    bw = find(all(S3.Gamma3==0,2));
    S3.Gamma0(bw(2),:) = S3.Gamma0(bw(1),:);
    S3.Gamma1(bw(2),:) = S3.Gamma1(bw(1),:);
    S3.Gamma2(bw(2),:) = S3.Gamma2(bw(1),:);
    S3.GammaBar(bw(2)) = S3.GammaBar(bw(1));
    SE(3) = S3;
    T = 40;
    reg = ones(1,T); reg(5:6) = 3; reg(8:12) = 2;
    nE = size(S3.Gamma2,2);
    sh = zeros(nE,10); sh(1,4) = 0.5;
    Ro = perfectforesightree_old(M(m).REEend,SE,reg,sh);
    [Rn,Cn] = perfectforesightree(M(m).REEend,SE,reg,sh);
    dS(m) = maxdiff(Rn,Ro); nP(m) = Cn.Info.NPinv;
    bS = bS && all(isfinite(Rn(1).G1(:)));
end
R(end+1) = rec('near-singular: pinv fallback = old',all(dS<=[M.tol]) && all(nP==2) && bS,...
               sprintf('pinv periods %s, max diff %s',mat2str(nP),mat2str(dS,2)));

%% Accuracy against a vpa reference
K = struct('Name',{},'REEend',{},'StateEq',{},'regidx',{},'shocks',{});
K(1) = struct('Name','mydsge WP0 A','REEend',P.REEend,'StateEq',P.StateEq,...
              'regidx',P.A.regidx,'shocks',P.A.shocks);
K(2) = struct('Name','mydsge WP0 B','REEend',P.REEend,'StateEq',P.StateEq,...
              'regidx',P.B.regidx,'shocks',P.B.shocks);
last = find([iModel(1:end-1)~=iModel(2:end),true]);
for j=last
    c = Calls(j);
    K(end+1) = struct('Name',sprintf('%s last call',M(iModel(j)).Name),'REEend',c.REEend,...
        'StateEq',c.StateEq,'regidx',c.regidx,'shocks',c.shocks); %#ok<AGROW>
end
[~,jw] = max(dOld);
if ~ismember(jw,last)
    c = Calls(jw);
    K(end+1) = struct('Name',sprintf('captured call %d',jw),'REEend',c.REEend,...
        'StateEq',c.StateEq,'regidx',c.regidx,'shocks',c.shocks);
end
kWc = numel(K); if ismember(jw,last), kWc = 2+find(last==jw); end
kW = zeros(1,numel(M));
for m=1:numel(M)
    % the case with the largest new-vs-old difference, plus random ones
    s = find([Case.m]==m);
    [~,iw] = max(D(s,1));
    jr = s(arrayfun(@(c) numel(c.regidx)<=40 && ~isempty(c.shocks),Case(s)));
    jj = unique([s(iw),jr(1:min(op.NVpa,numel(jr)))],'stable');
    kW(m) = numel(K)+1;
    for j=jj
        K(end+1) = struct('Name',sprintf('%s random %d',M(m).Name,j),'REEend',M(m).REEend,...
            'StateEq',M(m).StateEq,'regidx',Case(j).regidx,'shocks',Case(j).shocks); %#ok<AGROW>
    end
end
nK = numel(K);
E = zeros(nK,4);
parfor k=1:nK
    maxNumCompThreads(1);
    c = K(k);
    Rr = vparee(c.REEend,c.StateEq,c.regidx,c.shocks,34);
    Ro = perfectforesightree_old(c.REEend,c.StateEq,c.regidx,c.shocks);
    Rn = perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks);
    Rs = perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks,'SkipTerminal',0);
    E(k,:) = [maxdiff(Ro,Rr),maxdiff(Rn,Rr),maxdiff(Rs,Rr),maxdiff(Rn,Ro)];
end
fprintf('\nmax abs error vs 34-digit vpa recursion (GBar, G1, G2, all t)\n');
fprintf('%-24s %-11s %-11s %-11s %-11s\n','case','old(pinv)','new','new noskip','new-old');
for k=1:nK
    fprintf('%-24s %-11.3g %-11.3g %-11.3g %-11.3g\n',K(k).Name,E(k,:));
end
R(end+1) = rec('vpa reference: new <= Tol',max(E(:,2))<=op.Tol,...
               sprintf('%d cases, new max %.3g, noskip max %.3g, old max %.3g',...
                       nK,max(E(:,2)),max(E(:,3)),max(E(:,1))));
% new-vs-old above Tol: passes only if it is the old code's error
oldErr = @(k) E(k,2)<=op.Tol && E(k,1)>=0.5*E(k,4);
for m=1:numel(M)
    if ~R(idxR(m)).Pass
        R(idxR(m)).Pass = oldErr(kW(m));
        R(idxR(m)).Detail = sprintf('%s; worst case vs vpa: old %.3g, new %.3g',...
                                    R(idxR(m)).Detail,E(kW(m),1),E(kW(m),2));
    end
end
if ~R(idxRc).Pass
    R(idxRc).Pass = oldErr(kWc);
    R(idxRc).Detail = sprintf('%s; worst call vs vpa: old %.3g, new %.3g',...
                              R(idxRc).Detail,E(kWc,1),E(kWc,2));
end

%% Summary
fprintf('\n%-52s %-5s %s\n','check','pass','detail');
for j=1:numel(R)
    fprintf('%-52s %-5d %s\n',R(j).Name,R(j).Pass,R(j).Detail);
end
if all([R.Pass])
    fprintf('wp1_check_pfree: PASS (%d checks)\n',numel(R));
else
    error('wp1_check_pfree: FAILED (%d of %d checks)',nnz(~[R.Pass]),numel(R));
end
end

function REE = vparee(REEend,StateEq,regidx,shocks,dg)
% The original recursion in vpa (exact inverse instead of pinv).
digits(dg);
T = numel(regidx);
nsh = size(shocks,2);
GBar = vpa(REEend.GBar); G1 = vpa(REEend.G1); G2 = vpa(REEend.G2);
REE(T+1) = struct('GBar',REEend.GBar,'G1',REEend.G1,'G2',REEend.G2);
for t=T:-1:1
    S = StateEq(regidx(t));
    cv = ~all(S.Gamma3==0,2);
    G0 = vpa(S.Gamma0); Gm1 = vpa(S.Gamma1); Gb = vpa(S.GammaBar);
    if ~isempty(shocks) && t<nsh
        Gb(cv) = Gb(cv)-G0(cv,:)*(GBar+G2*vpa(shocks(:,t+1)));
    else
        Gb(cv) = Gb(cv)-G0(cv,:)*GBar;
    end
    G0(cv,:) = G0(cv,:)*G1-Gm1(cv,:);
    Gm1(cv,:) = 0;
    X = G0\[Gb,Gm1,vpa(S.Gamma2)];
    n = size(G0,1);
    GBar = X(:,1); G1 = X(:,2:n+1); G2 = X(:,n+2:end);
    REE(t) = struct('GBar',double(GBar),'G1',double(G1),'G2',double(G2));
end
end

function reg = randreg(T)
% random regime sequence: 1 to 3 ELB (regime 2) spells; sometimes ends in 2
reg = ones(1,T);
for s=1:randi(3)
    a = randi(T); b = min(T,a+randi(max(1,round(T/4)))-1);
    reg(a:b) = 2;
end
if rand<0.2, reg(end-randi(min(T,5))+1:end) = 2; end
end

function d = maxdiff(A,B)
d = 0;
if numel(A)~=numel(B), d = inf; return, end
for t=1:numel(A)
    d = max([d,max(abs(A(t).GBar(:)-B(t).GBar(:))),...
             max(abs(A(t).G1(:)-B(t).G1(:))),max(abs(A(t).G2(:)-B(t).G2(:)))]);
end
end

function r = rec(name,pass,detail)
r = struct('Name',name,'Pass',pass,'Detail',detail);
end
