function [REE,Cache] = perfectforesightree(REEend,StateEq,regidx,shocks,varargin)

% perfectforesightree
%
% Solve for the REE sequence of matrices in a (possibly) regime switching
% economy with perfect foresight.
%
% Usage
% -----
%   REE = perfectforesightree(REEend,StateEq,regidx)
%   REE = perfectforesightree(REEend,StateEq,regidx,shocks)
%   [REE,Cache] = perfectforesightree(REEend,StateEq,regidx,shocks,...
%                                     'Name',Value,...)
%
% Inputs
% ------
%
% REEend
%   structure with REE matrices for absorbing state, assume to prevail in the T+1 period
% StateEq
%   Structure with as many elements as regimes and for each element it has
% the following fields: Gamma0, Gamma1,GammaBar, Gamma2, Gamma3, such that
% we have backward looking (BL) equations written in the form
%     Gamma0*z{t} = GammaBar + Gamma1*z{t-1} + Gamma2*eps{t}
% and forward looking (FL) equations in the form
%     Gamma0*z{t+1} = GammaBar + Gamma1*z{t} + Gamma3*eta{t+1}
%   Notice that the system is written as big matrix including BL and FL. It
% does no require any given order of FL and BL equations and they can be
% interchanged, as long as any given equation is written in one of the
% above forms (no hybrids allowed).
%   This way of writing the system is thus consistent with the gensys
% setup, where z is the vector of all state space variables, eps is the
% vector of all innovations and eta the vector of all endogenous
% expectational errors.
%   Based on these matrices, the code will split the code into forward
% looking and backward looking equations as needed.
%
% regidx
%   Vector array containing the index of the regime that applies to that
% period. The last element determines which regime is used as the absorbing
% state, beyond which there are no expected regime changes nor innovations.
%
% shocks (optional)
%   Sequence of expected innovations that need to be incorporated into the
% numerical solution. Needs to have as many rows as the nummber of
% exogenous innovations in the model (as many as the columns in Gamma2) and
% as many columns as the number of periods under perfect foresight.
%   Default: zeros (no expected future innovations)
%
% Options (name-value pairs, all optional)
% ----------------------------------------
%
% 'Cache'
%   The Cache output of an earlier call. Whatever is still valid is reused:
%   - if only regidx(1:k) changed (e.g. the ELB guess-and-verify loop),
%     REE(k+1:T+1) is reused and only periods 1..k are solved again;
%   - if the shocks changed but regidx did not (e.g. many draws with the
%     same regime sequence), the G1/G2 sequence and the factorized system
%     matrices are reused and only the constants GBar are recomputed (one
%     pair of triangular solves per period instead of a factorization).
%   The cache is used only if T, StateEq, REEend and the options below are
%   identical to the earlier call; otherwise everything is recomputed.
%   Reused periods are bitwise identical to a full recomputation.
%   Default: [] (no cache)
% 'SkipTerminal'
%   1: the trailing periods in the terminal regime regidx(T) take G1 =
%   REEend.G1 and G2 = REEend.G2 (and GBar = REEend.GBar once no
%   anticipated shocks are left), without solving, provided REEend is a
%   fixed point of that regime's recursion (checked once, at t = T, to
%   'SkipTol'). The full recursion only adds rounding noise there. 0: full
%   recursion in every period.
%   Default: 1
% 'SkipTol'
%   Tolerance of the fixed-point check, max abs difference relative to
%   max(1,max abs of the REEend matrix). Default: 1e-10
% 'RcondTol'
%   If rcond of the period-t system matrix is below this (or NaN), that
%   period is solved with pinv, exactly as the original code did, instead
%   of an LU solve. Default: 1e-9
%
% Outputs
% -------
%
% REE
%   Structure with the following fields: Phi0, Phi1 and Phi2, such that the
% reduced form solution can be written as
%     z{t} = REE(t).GBar + REE(t).G1*z{t-1} + REE(t).G2*eps{t}
% and the length of REE is the same as regidx and shocks.
%
% Cache (optional)
%   Structure to pass back through the 'Cache' option. Cache.Info has
%   diagnostics of this call: Rcond (1 x T, NaN where not solved), NPinv
%   (periods solved with pinv), NSkip (terminal-regime periods set to
%   REEend's G1/G2; t = T is still solved once, for the check),
%   NReuse (periods whose G1/G2 came from the input cache), NGBarOnly
%   (periods where only GBar was recomputed), CacheUsed.
%
%
% Created: September 21, 2010 by Vasco Curdia
% Moved from vc-tools to vc-dsge on 2026-12-17. The original stays in
% vc-tools as perfectforesightree_old.m.
% 2026-12-17 (redesign WP1): no eval; LU solve with rcond check and pinv
% fallback; terminal-regime skip; optional cache and constant split.
% Results equal the original to 1e-10 (test/redesign/wp1_check_pfree.m).
% Copyright 2010-2026 by Vasco Curdia


%% Options
op.Cache = [];
op.SkipTerminal = 1;
op.SkipTol = 1e-10;
op.RcondTol = 1e-9;
if mod(numel(varargin),2)
    error('perfectforesightree: options must be name-value pairs')
end
for j=1:2:numel(varargin)
    if ~ischar(varargin{j}) || ~isfield(op,varargin{j})
        error('perfectforesightree: unknown option')
    end
    op.(varargin{j}) = varargin{j+1};
end

%% Preamble
REE = struct('GBar',{},'G1',{},'G2',{});
T = length(regidx);
regidx = regidx(:)';
nReg = length(StateEq);
isshocks = exist('shocks','var') && ~isempty(shocks);

%% Run checks (and per-regime pieces)
if isshocks
    [~,nshocks] = size(shocks);
    if nshocks>T
        error('regidx length needs to be at least as long as shock horizon')
    end
end
Reg = struct('cv',cell(1,nReg),'G0cv',[],'G1cv',[],'B1',[]);
for r=1:nReg
    S = StateEq(r);
    cv = ~all(S.Gamma3==0,2);
    if ~all(all(S.Gamma2(cv,:)==0))
        error('Forward Looking equations cannot respond to innovations.\n')
    end
    Reg(r).cv = cv;
    Reg(r).G0cv = S.Gamma0(cv,:);
    Reg(r).G1cv = S.Gamma1(cv,:);
    B1 = S.Gamma1;
    B1(cv,:) = 0;
    Reg(r).B1 = B1;
end

% Last shock column that enters the recursion: period t uses shocks(:,t+1)
% for t<nShEff. Trailing zero columns add exactly zero, so they are dropped.
nShEff = 0;
if isshocks
    nz = find(any(shocks~=0,1),1,'last');
    if ~isempty(nz), nShEff = nz; end
end

% Terminal block: trailing periods in regime regidx(T)
k0 = T+1;
if T>0
    k0 = find(regidx~=regidx(T),1,'last')+1;
    if isempty(k0), k0 = 1; end
end

%% Cache: what can be reused
wantCache = nargout>1;
kG = T;     % periods 1..kG need a new G1/G2 (and factorization)
kB = T;     % periods 1..kB need a new GBar
C = op.Cache;
cacheUsed = false;
if ~isempty(C)
    if isstruct(C) && isfield(C,'Version') && C.Version==1 && C.T==T ...
            && C.SkipTerminal==op.SkipTerminal && C.SkipTol==op.SkipTol ...
            && C.RcondTol==op.RcondTol ...
            && isequal(C.REEend,REEend) && isequal(C.StateEq,StateEq)
        cacheUsed = true;
        kd = find(regidx~=C.regidx,1,'last');
        if isempty(kd), kd = 0; end
        % shocks: column t+1 enters period t
        nE = size(REEend.G2,2);
        Sn = zeros(nE,T); So = Sn;
        if nShEff>0, Sn(:,1:nShEff) = shocks(:,1:nShEff); end
        if C.nShEff>0, So(:,1:C.nShEff) = C.shocks; end
        ks = find(any(Sn(:,2:end)~=So(:,2:end),1),1,'last');  % = column-1
        if isempty(ks), ks = 0; end
        kG = kd;
        kB = max(kd,ks);
    end
end

%% Use absolute state REE in T+1
REE(T+1).GBar = REEend.GBar;
REE(T+1).G1 = REEend.G1;
REE(T+1).G2 = REEend.G2;

Fac = cell(1,T);
Rc = nan(1,T);
nPinv = 0; nSkip = 0; nGBarOnly = 0;
if cacheUsed
    gateG = C.gateG; gateB = C.gateB; FacT = C.FacT;
else
    gateG = false; gateB = false; FacT = {};
end

%% Recursive REE solution
for t=T:-1:1
    r = regidx(t);
    R = Reg(r);
    S = StateEq(r);
    inBlock = op.SkipTerminal && t>=k0;
    if t>kB
        % everything from the cache
        REE(t) = C.REE(t);
        Fac{t} = C.Fac{t};
        continue
    end
    if t>kG
        % G1/G2 and factorization from the cache, new GBar
        REE(t).G1 = C.REE(t).G1;
        REE(t).G2 = C.REE(t).G2;
        Fac{t} = C.Fac{t};
        nGBarOnly = nGBarOnly+1;
    elseif inBlock && t<T && gateG
        % terminal regime, REEend is its fixed point: no solve
        REE(t).G1 = REEend.G1;
        REE(t).G2 = REEend.G2;
        Fac{t} = FacT;
        nSkip = nSkip+1;
    else
        A = S.Gamma0;
        A(R.cv,:) = R.G0cv*REE(t+1).G1-R.G1cv;
        rc = rcond(A);
        Rc(t) = rc;
        if rc>=op.RcondTol
            [L,U,p] = lu(A,'vector');
            G12 = U\(L\[R.B1(p,:),S.Gamma2(p,:)]);
            Fac{t} = {L,U,p};
        else
            % near-singular: exactly the original computation
            Ainv = pinv(A);
            G12 = [Ainv*R.B1,Ainv*S.Gamma2];
            Fac{t} = {Ainv};
            nPinv = nPinv+1;
        end
        nS = size(A,1);
        REE(t).G1 = G12(:,1:nS);
        REE(t).G2 = G12(:,nS+1:end);
        if inBlock && t==T
            % fixed-point check of REEend for the terminal regime
            gateG = numel(Fac{t})==3 && ...
                maxabs(REE(t).G1-REEend.G1)<=op.SkipTol*max(1,maxabs(REEend.G1)) && ...
                maxabs(REE(t).G2-REEend.G2)<=op.SkipTol*max(1,maxabs(REEend.G2));
            FacT = Fac{t};
            if gateG
                gb = solvefac(FacT,constant(S,R,REEend,[]));
                gateB = maxabs(gb-REEend.GBar)<=...
                        op.SkipTol*max(1,maxabs(REEend.GBar));
                REE(t).G1 = REEend.G1;
                REE(t).G2 = REEend.G2;
                nSkip = nSkip+1;
            end
        end
    end
    % constant
    if inBlock && gateG && gateB && t>=nShEff
        REE(t).GBar = REEend.GBar;
    else
        if t<nShEff
            c = constant(S,R,REE(t+1),shocks(:,t+1));
        else
            c = constant(S,R,REE(t+1),[]);
        end
        REE(t).GBar = solvefac(Fac{t},c);
    end
end

%% Cache output
if wantCache
    Cache.Version = 1;
    Cache.T = T;
    Cache.regidx = regidx;
    Cache.StateEq = StateEq;
    Cache.REEend = REEend;
    Cache.nShEff = nShEff;
    if nShEff>0
        Cache.shocks = shocks(:,1:nShEff);
    else
        Cache.shocks = [];
    end
    Cache.SkipTerminal = op.SkipTerminal;
    Cache.SkipTol = op.SkipTol;
    Cache.RcondTol = op.RcondTol;
    Cache.gateG = gateG;
    Cache.gateB = gateB;
    Cache.FacT = FacT;
    Cache.Fac = Fac;
    Cache.REE = REE;
    Cache.Info = struct('Rcond',Rc,'NPinv',nPinv,'NSkip',nSkip,...
        'NReuse',T-min(T,kG),'NGBarOnly',nGBarOnly,'CacheUsed',cacheUsed);
end

end

function c = constant(S,R,REEn,e)
% Period-t constant given next period's solution REEn and shock e (or []).
c = S.GammaBar;
if isempty(e)
    c(R.cv) = c(R.cv)-R.G0cv*REEn.GBar;
else
    c(R.cv) = c(R.cv)-R.G0cv*(REEn.GBar+REEn.G2*e);
end
end

function x = solvefac(F,b)
if numel(F)==3
    x = F{2}\(F{1}\b(F{3}));
else
    x = F{1}*b;
end
end

function m = maxabs(X)
m = max(abs(X(:)));
if isempty(m), m = 0; end
end
