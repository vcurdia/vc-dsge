function PF = wp0_pfcase(model,x)
% wp0_pfcase  Perfect-foresight ELB test case for mydsge (WP0 fixture and
% its checks). Uses whichever perfectforesightree is on the path.
%
% Perfect foresight with an ELB regime: regime 1 is the model, regime 2
% replaces the policy rule by irlevel_t = 0, i.e. ir_t = -(ra+pistar)/400.
% Case A: a fixed regime sequence (peg for 6 periods) with a contemporaneous
% and an anticipated (news) shock. Case B: guess-and-verify ELB duration
% after a large demand shock, iterating on the shadow rate.

m = model.solveree(x);
if ~m.Status, error('wp0_pfcase: draw does not solve'), end
SE1 = m.StateEq;
nS = model.StateVar.N;
iIr = find(strcmp(model.StateVar.Names,'ir'));
iEi = find(strcmp(model.ShockVar.Names,'ei'));
iEd = find(strcmp(model.ShockVar.Names,'edelta'));
rowRule = find(SE1.Gamma2(:,iEi)~=0);
if numel(rowRule)~=1, error('wp0_pfcase: policy rule row not unique'), end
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
if ~found, error('wp0_pfcase: no shock size makes the ELB bind'), end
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
fprintf('wp0_pfcase B: shock %g, ELB periods %d, iterations %d\n',...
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
