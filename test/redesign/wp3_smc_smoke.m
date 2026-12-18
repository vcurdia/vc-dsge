function wp3_smc_smoke(tag)

% wp3_smc_smoke
%
% WP3 smoke test: the (unvalidated, draft) SMC sampler still runs on mydsge
% after loglh/postlpdf were rewired through kalmanfilter. Small settings
% (400 particles, 10 fixed stages, 4 workers), fixed seed, on a COPY of
% the WP0 estimated model, in work/smc-<tag>/. Run once on main and once
% on the branch and compare the saved results (they should be identical:
% the likelihood is bitwise identical).
%
% Usage (fresh session):
%   cd test/redesign/work/mydsge-main
%   matlab -batch "setpath; addpath('../..'); wp3_smc_smoke('main')"
%   matlab -batch "setpath; addpath('../..'); setpath_redesign; wp3_smc_smoke('redesign')"
%
% Created: 2026-12-17 (redesign WP3)

maxNumCompThreads(1);
here = fileparts(mfilename('fullpath'));
src = fullfile(here,'work','mydsge-main','mydsge');
out = fullfile(here,'work',['smc-',tag]);
if ~isfolder(out), mkdir(out), end
addpath(src)
S = load(fullfile(src,'mydsge.mat'),'model');
model = copy(S.model);
cd(out)
c = parcluster('Processes'); c.NumWorkers = 4; pool = c.parpool(4);
op = struct('NParticles',400,'NPhi',10,'NBlocksPar',4,'Seed',1,...
            'NDrawsRedux',1000,'Diagnostics',0,'Verbose',1);
model.smc(op);
delete(pool)
R = model.Post.SMCSample;
save(fullfile(out,'smc_result.mat'),'R','-v7')
fprintf('wp3_smc_smoke(%s): DSGE.Model = %s\n',tag,which('DSGE.Model'));
if isfield(R,'LogMDD'), fprintf('log-MDD = %.10f\n',R.LogMDD); end
end
