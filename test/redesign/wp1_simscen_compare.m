function wp1_simscen_compare(mode,dsgeDir)

% wp1_simscen_compare
%
% Rerun the WP0 sim-scenarios ELB driver (fixtures/simscen/makesim_wp0.m,
% in work/simscen/sim/) with perfectforesightree replaced by a wrapper that
% calls the NEW perfectforesightree (from dsgeDir) with fixed options, and
% compare the outputs with the fixture (old code) and with each other:
%   mode 'pinv'   : 'RcondTol',inf,'SkipTerminal',0 (pinv everywhere; must
%                   reproduce the fixture bitwise);
%   mode 'noskip' : 'SkipTerminal',0 (LU only, within 1e-11 of a vpa
%                   recursion, see wp1_check_pfree).
% Output: work/wp1_simscen_<mode>.mat (struct fx, as the fixture).
% Shows that the States differences of check_wp0_simscen at the 1e-9 level
% come from the old pinv code's rounding error, not from the new code.
%
% Usage (fresh session, one per mode):
%   matlab -batch "addpath('<repo>/test/redesign'); wp1_simscen_compare('noskip','<repo>')"
%
% Created: 2026-12-17 (redesign WP1)

here = fileparts(mfilename('fullpath'));
work = fullfile(here,'work');
switch mode
    case 'pinv',   opts = '''RcondTol'',inf,''SkipTerminal'',0';
    case 'noskip', opts = '''SkipTerminal'',0';
    otherwise, error('wp1_simscen_compare: unknown mode')
end
wDir = fullfile(work,['wp1_wrap_',mode]);
if isfolder(wDir), rmdir(wDir,'s'), end
mkdir(wDir);
% renamed copy of the new code, and the wrapper
src = fileread(fullfile(dsgeDir,'perfectforesightree.m'));
src = regexprep(src,'^function \[REE,Cache\] = perfectforesightree\(',...
                'function [REE,Cache] = perfectforesightree_wp1(','once');
fid = fopen(fullfile(wDir,'perfectforesightree_wp1.m'),'w'); fwrite(fid,src); fclose(fid);
fid = fopen(fullfile(wDir,'perfectforesightree.m'),'w');
fprintf(fid,'%s\n',...
  'function REE = perfectforesightree(REEend,StateEq,regidx,shocks)',...
  sprintf('REE = perfectforesightree_wp1(REEend,StateEq,regidx,shocks,%s);',opts),...
  'end');
fclose(fid);
simDir = fullfile(work,'simscen','sim');
src = fileread(fullfile(here,'fixtures','simscen','makesim_wp0.m'));
a = sprintf('setpath\nmaxNumCompThreads(1);');
if ~contains(src,a), error('wp1_simscen_compare: driver layout changed'), end
src = strrep(src,a,sprintf('setpath\naddpath(''%s'');\nmaxNumCompThreads(1);',wDir));
outName = sprintf('wp1_simscen_%s.mat',mode);
src = strrep(src,'wp0_simscen_fixture.mat',outName);
fid = fopen(fullfile(simDir,'makesim_wp1compare.m'),'w'); fwrite(fid,src); fclose(fid);
wd = pwd; cd(simDir)
evalin('base','makesim_wp1compare');
cd(wd)
movefile(fullfile(simDir,outName),fullfile(work,outName));
fprintf('wp1_simscen_compare: perfectforesightree = %s\n',which('perfectforesightree'));
% compare
F = load(fullfile(here,'fixtures','simscen','wp0_simscen_fixture.mat')); F = F.fx;
N = load(fullfile(work,outName)); N = N.fx;
X = {'fixture (old)',F; mode,N};
chk = fullfile(simDir,'wp0_simscen_check.mat');
if isfile(chk), Ck = load(chk); X(end+1,:) = {'check (new default)',Ck.fx}; end
fn = {'States','SDecomp','WelfareStatesCE'};
fprintf('\nmax|diff| %-40s %s\n','pair',strjoin(fn,'  '));
for i=1:size(X,1)
    for j=i+1:size(X,1)
        d = cellfun(@(f) max(abs(X{i,2}.(f)(:)-X{j,2}.(f)(:)),[],'omitnan'),fn);
        fprintf('          %-40s %s   RegIdx same %d, bitwise States %d\n',...
                [X{i,1},' vs ',X{j,1}],sprintf('%-9.3g ',d),...
                isequal(X{i,2}.RegIdx,X{j,2}.RegIdx),isequaln(X{i,2}.States,X{j,2}.States));
    end
end
end
