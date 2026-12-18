function setpath_redesign(dsgeDir)

% setpath_redesign
%
% Put the redesign worktrees on the MATLAB path INSTEAD of the main
% checkouts, for tests of branch redesign-projections-regimes.
%
% Projects' own setpath.m hard-code ~/matlab/vc-dsge and ~/matlab/vc-tools.
% Call this AFTER a project's setpath: it removes the main checkouts and
% adds the worktrees, so there is never a second +DSGE package on the path.
% Never edit the projects' setpath.m. Call it in a FRESH MATLAB session
% (e.g. matlab -batch), before any DSGE object is created, so no class from
% the main checkout is already loaded.
%
% setpath_redesign(dsgeDir) uses another vc-dsge worktree instead of
% ~/matlab/vc-dsge-redesign (e.g. a background agent's own worktree).
%
% See also: doc/redesign-projections-regimes.md (section 8)
%
% Created: 2026-12-17 (redesign setup)

home = char(java.lang.System.getProperty('user.home'));
mainDirs = {fullfile(home,'matlab','vc-dsge'), fullfile(home,'matlab','vc-tools')};
if nargin<1 || isempty(dsgeDir)
    dsgeDir = fullfile(home,'matlab','vc-dsge-redesign');
end
newDirs  = {dsgeDir, fullfile(home,'matlab','vc-tools-redesign')};
p = strsplit(path,pathsep);
for j=1:numel(mainDirs)
    if any(strcmp(p,mainDirs{j}))
        rmpath(mainDirs{j});
    end
end
for j=1:numel(newDirs)
    if ~isfolder(newDirs{j})
        error('setpath_redesign: missing worktree %s',newDirs{j})
    end
end
addpath(newDirs{:});
w = which('DSGE.Model');
if ~startsWith(w,newDirs{1})
    error('setpath_redesign: DSGE.Model resolves to %s, not the worktree',w)
end
fprintf('setpath_redesign: using %s and %s\n',newDirs{:});
end
