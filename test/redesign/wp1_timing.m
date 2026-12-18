function Tab = wp1_timing(varargin)

% wp1_timing
%
% Timing of perfectforesightree (new, on the path) vs perfectforesightree_old,
% single-threaded (maxNumCompThreads(1)), serial. Cases:
%   - one call, T = 40 and T = 96 (the sim-scenarios horizon), on mydsge
%     (n=13) and the sim-scenarios opt (n=84) and rulern (n=38) models,
%     with an ELB spell in the middle and no anticipated shocks, and with
%     anticipated shocks over the whole horizon;
%   - the whole ELB guess-and-verify loop of the WP0 sim-scenarios run
%     (the captured calls, work/wp1_simscen_calls.mat), per policy: old,
%     new, new + cache chained across iterations;
%   - 10 calls where only regidx(1:12) changes and a later ELB spell
%     (t=40..60) stays: old, new, new + cache;
%   - constant split: 100 shock draws with the same regime sequence (T=96):
%     old, new, new + cache from the first draw.
% Times are the median of NRep repetitions.
%
% Usage (fresh session):
%   matlab -batch "addpath('<repo>/test/redesign'); setpath_redesign('<repo>'); wp1_timing"
%
% Created: 2026-12-17 (redesign WP1)

op.NRep = 9;
for j=1:2:numel(varargin), op.(varargin{j}) = varargin{j+1}; end
maxNumCompThreads(1);
here = fileparts(mfilename('fullpath'));
P = load(fullfile(here,'fixtures','mydsge','wp0_mydsge.mat'),'PF'); P = P.PF;
Calls = load(fullfile(here,'work','wp1_simscen_calls.mat')); Calls = Calls.C;
grp = cumsum([1,arrayfun(@(j) ~isequal(Calls(j).StateEq,Calls(j-1).StateEq),2:numel(Calls))]);
pol = {'opt','rulenorn','rulern'};
Mod = {'mydsge',P.StateEq,P.REEend; 'simscen opt',Calls(find(grp==1,1)).StateEq,...
       Calls(find(grp==1,1)).REEend; 'simscen rulern',Calls(find(grp==3,1)).StateEq,...
       Calls(find(grp==3,1)).REEend};
Tab = {};
rng(1);
fprintf('\n%-44s %10s %10s %10s %8s\n','case','old [ms]','new [ms]','cache [ms]','speedup');
for m=1:size(Mod,1)
    SE = Mod{m,2}; RE = Mod{m,3}; nE = size(SE(1).Gamma2,2);
    for T=[40 96]
        reg = ones(1,T); reg(round(T/4):round(T/2)) = 2;
        for withShocks=[0 1]
            if withShocks, sh = 0.1*randn(nE,T); else, sh = zeros(nE,T); end
            to = tm(@() perfectforesightree_old(RE,SE,reg,sh),op.NRep);
            tn = tm(@() perfectforesightree(RE,SE,reg,sh),op.NRep);
            name = sprintf('%s T=%d ELB %d-%d%s',Mod{m,1},T,round(T/4),round(T/2),...
                           repmat(' +shocks',1,withShocks));
            row(name,to,tn,nan);
        end
    end
end
% ELB loops of the sim-scenarios run
for g=1:3
    jj = find(grp==g);
    to = tm(@() loopcalls(Calls(jj),0),op.NRep);
    tn = tm(@() loopcalls(Calls(jj),1),op.NRep);
    tc = tm(@() loopcalls(Calls(jj),2),op.NRep);
    row(sprintf('simscen %s ELB loop (%d calls, T=96)',pol{g},numel(jj)),to,tn,tc);
end
% cache when only early periods change: ELB 40-60 fixed, regidx(1:k)
% changes (k = 3..12) over 10 calls
for g=[1 3]
    c = Calls(find(grp==g,1));
    T = numel(c.regidx);
    Rg = ones(10,T); Rg(:,40:60) = 2;
    for i=1:10, Rg(i,3:2+i) = 2; end
    to = tm(@() seqcalls(c,Rg,0),op.NRep);
    tn = tm(@() seqcalls(c,Rg,1),op.NRep);
    tc = tm(@() seqcalls(c,Rg,2),op.NRep);
    row(sprintf('simscen %s 10 calls, only regidx(1:12) changes',pol{g}),to,tn,tc);
end
% constant split: 100 draws with the same regime sequence
for g=[1 3]
    c = Calls(find(grp==g,1,'last'));
    nE = size(c.StateEq(1).Gamma2,2); T = numel(c.regidx);
    Sh = 0.1*randn(nE,T,100);
    to = tm(@() draws(c,Sh,0),max(1,round(op.NRep/2)));
    tn = tm(@() draws(c,Sh,1),max(1,round(op.NRep/2)));
    tc = tm(@() draws(c,Sh,2),max(1,round(op.NRep/2)));
    row(sprintf('simscen %s 100 shock draws, same regidx',pol{g}),to,tn,tc);
end

    function row(name,to,tn,tc)
        best = min(tn,tc);
        fprintf('%-44s %10.2f %10.2f %10.2f %7.1fx\n',name,1e3*to,1e3*tn,1e3*tc,to/best);
        Tab(end+1,:) = {name,1e3*to,1e3*tn,1e3*tc};
    end
end

function loopcalls(C,mode)
Cc = [];
for j=1:numel(C)
    c = C(j);
    switch mode
        case 0, perfectforesightree_old(c.REEend,c.StateEq,c.regidx,c.shocks);
        case 1, perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks);
        case 2, [~,Cc] = perfectforesightree(c.REEend,c.StateEq,c.regidx,c.shocks,'Cache',Cc);
    end
end
end

function seqcalls(c,Rg,mode)
Cc = [];
for i=1:size(Rg,1)
    switch mode
        case 0, perfectforesightree_old(c.REEend,c.StateEq,Rg(i,:),c.shocks);
        case 1, perfectforesightree(c.REEend,c.StateEq,Rg(i,:),c.shocks);
        case 2, [~,Cc] = perfectforesightree(c.REEend,c.StateEq,Rg(i,:),c.shocks,'Cache',Cc);
    end
end
end

function draws(c,Sh,mode)
Cc = [];
for d=1:size(Sh,3)
    switch mode
        case 0, perfectforesightree_old(c.REEend,c.StateEq,c.regidx,Sh(:,:,d));
        case 1, perfectforesightree(c.REEend,c.StateEq,c.regidx,Sh(:,:,d));
        case 2
            if d==1
                [~,Cc] = perfectforesightree(c.REEend,c.StateEq,c.regidx,Sh(:,:,d));
            else
                perfectforesightree(c.REEend,c.StateEq,c.regidx,Sh(:,:,d),'Cache',Cc);
            end
    end
end
end

function t = tm(f,n)
f();   % warm up
x = zeros(1,n);
for i=1:n
    tic; f(); x(i) = toc;
end
t = median(x);
end
