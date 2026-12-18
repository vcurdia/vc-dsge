function check_wp0_simscen(useRedesign,dsgeDir,tolPath)

% check_wp0_simscen
%
% Compatibility check against the WP0 sim-scenarios ELB fixture
% (fixtures/simscen/). Writes a driver from fixtures/simscen/makesim_wp0.m
% into the scratch copy work/simscen/sim/ (optionally swapping in the
% redesign path right after the project's setpath), runs it, and compares
% the ELB regime sequences (identical) and the other outputs (max abs diff,
% bitwise flag). Errors if a check fails.
%
% Tolerances (decided by Vasco, 2026-12-17, with WP1): RegIdx/ELBCheck must
% be identical; States, SDecomp and WelfareStatesCE within tolPath
% (default 1e-8), because WP1's LU solve is more accurate than the old
% per-period pinv on these near-singular period systems (old error up to
% 2e-8 vs a vpa reference, new within 7.4e-11; doc/redesign-wp1-notes.md);
% all other outputs within 1e-10. The old code is still reproduced BITWISE
% by perfectforesightree(...,'RcondTol',inf,'SkipTerminal',0), checked by
% wp1_simscen_compare.
%
% Usage (fresh session; the driver itself calls the project's setpath):
%   matlab -batch "addpath('<repo>/test/redesign'); check_wp0_simscen(1)"
%   check_wp0_simscen(0)            % main path (sanity check)
%   check_wp0_simscen(1,dsgeDir)    % another vc-dsge worktree
%
% Created: 2026-12-17 (redesign WP0)

if nargin<1, useRedesign = 1; end
if nargin<2, dsgeDir = ''; end
if nargin<3 || isempty(tolPath), tolPath = 1e-8; end
here = fileparts(mfilename('fullpath'));
simDir = fullfile(here,'work','simscen','sim');
src = fileread(fullfile(here,'fixtures','simscen','makesim_wp0.m'));
a = sprintf('setpath\nmaxNumCompThreads(1);');
if ~contains(src,a), error('check_wp0_simscen: driver layout changed'), end
if useRedesign
    sw = sprintf('setpath\naddpath(''%s''); setpath_redesign(''%s'');\nmaxNumCompThreads(1);',...
                 here,dsgeDir);
    src = strrep(src,a,sw);
end
src = strrep(src,'wp0_simscen_fixture.mat','wp0_simscen_check.mat');
fid = fopen(fullfile(simDir,'makesim_check.m'),'w'); fwrite(fid,src); fclose(fid);
wd = pwd; cd(simDir)
outFile = fullfile(simDir,'wp0_simscen_check.mat');
if isfile(outFile), delete(outFile), end
evalin('base','makesim_check');          % clears the base workspace only
cd(wd)
fprintf('check_wp0_simscen: DSGE.Model = %s\n',which('DSGE.Model'));
fprintf('check_wp0_simscen: perfectforesightree = %s\n',which('perfectforesightree'));
N = load(outFile); N = N.fx;
F = load(fullfile(here,'fixtures','simscen','wp0_simscen_fixture.mat')); F = F.fx;
okReg = isequal(N.RegIdx,F.RegIdx) && isequal(N.ELBCheck,F.ELBCheck);
fn = {'States','IRF','SDecomp','WelfareCE','WelfarePiE','Variance','WelfareStatesCE'};
pathFields = {'States','SDecomp','WelfareStatesCE'};
fprintf('\n%-16s %-12s %-8s %s\n','field','max|diff|','bitwise','tol');
okAll = okReg; 
for k=1:numel(fn)
    a = N.(fn{k}); b = F.(fn{k});
    if ~isequal(size(a),size(b)), d = inf; else, d = max(abs(a(:)-b(:)),[],'omitnan'); end
    if isempty(d), d = 0; end
    bw = isequaln(a,b);
    tol = 1e-10; if ismember(fn{k},pathFields), tol = tolPath; end
    fprintf('%-16s %-12.3g %-8d %.0e\n',fn{k},d,bw,tol);
    okAll = okAll && (bw || d<=tol);
end
fprintf('RegIdx/ELBCheck identical: %d\n',okReg);
if ~okAll, error('check_wp0_simscen: FAILED'), end
fprintf('check_wp0_simscen: PASS\n');
end
