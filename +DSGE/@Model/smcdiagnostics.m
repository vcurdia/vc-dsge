function smcdiagnostics(obj,varargin)

% smcdiagnostics
%
% Diagnostics for an SMC run (see smc). Two modes:
%
%   Per-stage (op.Across=0, the default when a single run is present):
%     Prints and plots the per-stage trace stored in Post.SMCSample.Trace:
%       - phi schedule (phi vs stage)
%       - ESS before resampling vs phi
%       - resample events
%       - mutation acceptance rate vs phi
%       - adaptive scale (cTune) vs phi
%       - unique-particle fraction vs phi
%       - running log-MDD
%
%   Across-seed (op.Across=1, requires Post.SMCSample.Seeds from NSeeds>1):
%     Assesses convergence by REPLICATION -- the SMC analogue of R-hat/augment.
%       - log-MDD mean +/- sd across seeds (Herbst-Schorfheide accuracy gauge)
%       - per-parameter posterior mean/quantile spread across seeds
%       - flags any parameter whose cross-seed spread exceeds a tolerance
%
% Options (op.*):
%   Across        auto    1 = across-seed; 0 = per-stage; []=auto-detect
%   Plot          1       produce plots
%   PlotDir       'plots-smc/'
%   Fig.Visible   'off'
%   TolMeanSD     0.25    flag param if cross-seed sd(mean) > TolMeanSD*postSD
%   Verbose       1
%
% See also:
% DSGE.Model, smc, smcmutate, mcmcconvergence
%
% ...........................................................................
%
% Created: 2026-09-25 by Vasco Curdia
% Copyright 2026 Vasco Curdia


%% Options
op.Across = [];
op.Plot = 1;
op.PlotDir = 'plots-smc/';
op.Fig.Visible = 'off';
op.TolMeanSD = 0.25;
op.Verbose = 1;
op = updateoptions(op,varargin{:});

if isempty(op.Across)
    op.Across = isfield(obj.Post.SMCSample,'Seeds') && ...
        numel(obj.Post.SMCSample.Seeds)>1;
end

if op.Plot && ~isfolder(op.PlotDir), mkdir(op.PlotDir), end

if op.Across
    across_seed(obj,op);
else
    per_stage(obj,op);
end

end


% =========================================================================
function per_stage(obj,op)

if ~isfield(obj.Post.SMCSample,'Trace')
    % if seeds exist, use the first seed's trace
    if isfield(obj.Post.SMCSample,'Seeds')
        tr = obj.Post.SMCSample.Seeds{1}.Trace;
        run = obj.Post.SMCSample.Seeds{1};
    else
        error('smcdiagnostics:noTrace','No SMC trace found. Run model.smc first.');
    end
else
    tr = obj.Post.SMCSample.Trace;
    run = obj.Post.SMCSample;
end

nStages = numel(tr.phi);
logMDD = cumsum(tr.logMDDinc);

if op.Verbose
    fprintf('\nSMC per-stage diagnostics\n');
    fprintf('=========================\n');
    fprintf('particles      : %.0f\n',run.NParticles);
    fprintf('tempering stages: %.0f\n',nStages);
    fprintf('final phi       : %.4f\n',tr.phi(end));
    fprintf('resample events : %.0f\n',sum(tr.Resampled));
    fprintf('log-MDD         : %.4f\n',logMDD(end));
    fprintf('mean acceptance : %.1f%%\n',mean(tr.AcceptRate)*100);
    fprintf('min unique frac : %.1f%%\n',min(tr.UniqueFrac)*100);
    fprintf('\n');
    fprintf('%5s %8s %10s %6s %8s %7s %8s\n',...
            'stage','phi','ESSpre','resmp','accept%','cTune','uniq%');
    for s=1:nStages
        fprintf('%5.0f %8.4f %10.0f %6.0f %8.1f %7.3f %8.1f\n',...
                s,tr.phi(s),tr.ESSpre(s),tr.Resampled(s),...
                tr.AcceptRate(s)*100,tr.CTune(s),tr.UniqueFrac(s)*100);
    end
    fprintf('\n');
end

if ~op.Plot, return, end

hfig = figure('Visible',op.Fig.Visible);
subplot(3,2,1); plot(1:nStages,tr.phi,'-o'); title('\phi schedule');
    xlabel('stage'); ylabel('\phi'); ylim([0 1]); grid on
subplot(3,2,2); semilogy(tr.phi,tr.ESSpre,'-o'); title('ESS (pre-resample) vs \phi');
    xlabel('\phi'); ylabel('ESS'); grid on
subplot(3,2,3); plot(tr.phi,tr.AcceptRate*100,'-o'); title('mutation acceptance');
    xlabel('\phi'); ylabel('accept %'); grid on
subplot(3,2,4); plot(tr.phi,tr.CTune,'-o'); title('adaptive scale c');
    xlabel('\phi'); ylabel('c'); grid on
subplot(3,2,5); plot(tr.phi,tr.UniqueFrac*100,'-o'); title('unique-particle fraction');
    xlabel('\phi'); ylabel('unique %'); grid on
subplot(3,2,6); plot(tr.phi,logMDD,'-o'); title('running log-MDD');
    xlabel('\phi'); ylabel('log-MDD'); grid on
fn = sprintf('%s%s-smc-diagnostics',op.PlotDir,obj.Name);
print(hfig,'-dpdf',fn);
close(hfig);
if op.Verbose, fprintf('Saved diagnostics plot to: %s.pdf\n',fn); end

end


% =========================================================================
function across_seed(obj,op)

seeds = obj.Post.SMCSample.Seeds;
nSeed = numel(seeds);
pIdx = obj.Post.EstimateIdx;
pNames = obj.Param.Names(pIdx);
np = obj.Post.NEstimate;

%% log-MDD across seeds
logMDD = cellfun(@(r) r.LogMDD,seeds);

%% per-seed weighted posterior mean/sd/quantiles
Mean = zeros(np,nSeed);
SDp = zeros(np,nSeed);
for s=1:nSeed
    X = seeds{s}.Particles;
    W = seeds{s}.Weights(:)'; W = W/sum(W);
    mu = X*W';
    Mean(:,s) = mu;
    Xc = X - mu;
    V = (Xc.*W)*Xc';
    SDp(:,s) = sqrt(max(diag(V),0));
end
meanSpread = std(Mean,0,2);          % sd across seeds of the posterior mean
postSD = mean(SDp,2);                % typical posterior sd per param
relSpread = meanSpread./max(postSD,realmin);
flag = relSpread > op.TolMeanSD;

if op.Verbose
    fprintf('\nSMC across-seed convergence diagnostics (%.0f seeds)\n',nSeed);
    fprintf('=====================================================\n');
    fprintf('log-MDD per seed : ');
    fprintf('%.3f ',logMDD); fprintf('\n');
    fprintf('log-MDD mean     : %.4f\n',mean(logMDD));
    fprintf('log-MDD sd       : %.4f   <-- primary accuracy gauge (want small)\n',...
            std(logMDD));
    fprintf('\nPer-parameter cross-seed spread of posterior mean:\n');
    nl = max(cellfun('length',pNames));
    fprintf(['%',int2str(nl),'s  %10s %10s %8s  %s\n'],...
            'param','mean(seed)','sd(seed)','sd/postSD','flag');
    for k=1:np
        fprintf(['%',int2str(nl),'s  %10.4f %10.4f %8.3f  %s\n'],...
                pNames{k},mean(Mean(k,:)),meanSpread(k),relSpread(k),...
                ternary(flag(k),'<== CHECK',''));
    end
    if any(flag)
        fprintf('\n%.0f parameter(s) flagged: cross-seed spread > %.2f * postSD.\n',...
                sum(flag),op.TolMeanSD);
        fprintf('Consider more particles / mutation steps.\n');
    else
        fprintf('\nAll parameters within tolerance. Seeds agree.\n');
    end
    fprintf('\n');
end

%% store summary
obj.Post.SMCSample.Convergence.LogMDD = logMDD;
obj.Post.SMCSample.Convergence.LogMDDMean = mean(logMDD);
obj.Post.SMCSample.Convergence.LogMDDSD = std(logMDD);
obj.Post.SMCSample.Convergence.MeanSpread = meanSpread;
obj.Post.SMCSample.Convergence.RelSpread = relSpread;
obj.Post.SMCSample.Convergence.Flag = flag;

if ~op.Plot, return, end

hfig = figure('Visible',op.Fig.Visible);
subplot(2,1,1);
    bar(logMDD-mean(logMDD));
    title(sprintf('log-MDD deviation from mean (sd=%.3f)',std(logMDD)));
    xlabel('seed'); ylabel('log-MDD - mean'); grid on
subplot(2,1,2);
    bar(relSpread); hold on
    yline(op.TolMeanSD,'r--');
    title('cross-seed spread of posterior mean (relative to posterior sd)');
    xlabel('parameter'); ylabel('sd(mean)/postSD'); grid on
fn = sprintf('%s%s-smc-convergence',op.PlotDir,obj.Name);
print(hfig,'-dpdf',fn);
close(hfig);
if op.Verbose, fprintf('Saved convergence plot to: %s.pdf\n',fn); end

end


% =========================================================================
function s = ternary(cond,a,b)
if cond, s = a; else, s = b; end
end
