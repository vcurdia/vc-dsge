function check_wp0_simscen(useRedesign,dsgeDir)

% check_wp0_simscen
%
% Compatibility check against the WP0 sim-scenarios ELB fixture
% (fixtures/simscen/). Writes a driver from fixtures/simscen/makesim_wp0.m
% into the scratch copy work/simscen/sim/ (optionally swapping in the
% redesign path right after the project's setpath), runs it, and compares
% the ELB regime sequences (identical) and the other outputs (max abs diff,
% bitwise flag). Errors if a check fails.
%
% Usage (fresh session; the driver itself calls the project's setpath):
%   matlab -batch "addpath('<repo>/test/redesign'); check_wp0_simscen(1)"
%   check_wp0_simscen(0)            % main path (sanity check)
%   check_wp0_simscen(1,dsgeDir)    % another vc-dsge worktree
%
% Created: 2026-12-17 (redesign WP0)

if nargin<1, useRedesign = 1; end
if nargin<2, dsgeDir = ''; end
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
fprintf('\n%-16s %-12s %s\n','field','max|diff|','bitwise');
okAll = okReg; 
for k=1:numel(fn)
    a = N.(fn{k}); b = F.(fn{k});
    if ~isequal(size(a),size(b)), d = inf; else, d = max(abs(a(:)-b(:)),[],'omitnan'); end
    if isempty(d), d = 0; end
    bw = isequaln(a,b);
    fprintf('%-16s %-12.3g %d\n',fn{k},d,bw);
    okAll = okAll && (bw || d<=1e-10);
end
fprintf('RegIdx/ELBCheck identical: %d\n',okReg);
if ~okAll, error('check_wp0_simscen: FAILED'), end
fprintf('check_wp0_simscen: PASS\n');
end
