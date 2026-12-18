% function  makesim(varargin)
% simliftoff
%
% Simulate the model. 
%
% See also:
% VC-DSGE
%
%
% Created: May 14, 2019 by Vasco Curdia


%% Preamble
clear all
setpath
maxNumCompThreads(1); % WP0: single-threaded for bitwise reproducibility
rng(0)
tt = TimeTracker;

%% setup
sim = ModelSim;
% sim spec = EstName without the sample (built by sim/setupnkp1y or sim/setupnk)
sim.EstName = 'nk1y-rn-cpih-rf4SEP-1987q1-2019q4';
% sim.EstName = 'nk1y-rn5y-cpih-rf4SEP-1987q1-2019q4';
% sim.EstName = 'nk-rn-rf4SEP-1987q1-2019q4';

% Optional: rule responds to rn5y instead of rn, keeping the parameter
% estimates from EstName (the rn estimation). phirn/phirn5y are calibrated in
% the estimation and copied with the estimated parameters, so they must be
% overridden here. The baseline ('data') is then no longer the estimated model:
% history is re-fit under the rn5y rule.
% sim.SetParam = [sim.SetParam; {'phirn',0; 'phirn5y',1}];
% sim.NameTag = '-rulern5y';
% sim.Pers = 1;

% sim.Shocks2Show = {'ez';'ezbar';'erncb'};
% sim.Dist = 'PriorMedian';
% sim.Dist = 'PostDraws';
sim.Dist = 'PostMedian';
sim.NDraws = 1;

% modify params
% sim.SetParam(end+1,:) = {'sigmarncb',0.25};
% sim.SetParam(end+1,:) = {'alphap',0.9};
% sim.SetParam = [sim.SetParam;
%                 {'eta', 0;
%                  'iotap', 0;
%                  % 'alphap', 0.7; %0.7
%                 }];
% rhonew = 0.8;
% sim.SetParam = [sim.SetParam;
%                 {'rhoz', rhonew;
%                  'rholambda', rhonew}];

sim.WelfareCoef = {'pi',1;
                   'x',1/16;
                   'dR',1;
                  }; % 1e-6 % 1

sim.addaltpol('opt','PrettyName','Optimal','Opt',1);
sim.CheckELB = 1; % WP0 fixture (scratch copy only)
% sim.addaltpol('timeless','Timeless',1);
% sim.addaltpol('disc','Discretion',1);
% sim.addaltpol('optbc','Opt',1,'Coef',{'pi',1;
%                                       'x',1/16;
%                                       'dR',1});

% alternative rules use the estimated rule coefficients (at sim.Dist)
sim.checkoptions
sim.loadestimation
estp = cell2struct(num2cell(sim.EstDraws(:,1)),sim.EstModel.Param.Names,1);
sim.Rule.rhor = estp.rhor;
sim.Rule.phipi = estp.phipi;
sim.Rule.phipi4 = estp.phipi4;
sim.Rule.phix = estp.phix;
sim.Rule.phidx = 0; % not in the estimated rule
sim.Rule.phirn = 1;
% sim.Rule.rhor = 0.87;
% sim.Rule.phipi = 1.81; %1.5;
% sim.Rule.phix = 0.53;
% sim.Rule.phidx = 0.12;
% sim.Rule.phirn = 1;
% sim.Rule.rhor = 0.8;
% sim.Rule.phipi = 1.5; %1.5;
% sim.Rule.phix = 0.5;
% sim.Rule.phidx = 0;
% sim.Rule.phirn = 1;

% overriding the estimated rule in the baseline ('data') is off, so the
% baseline reproduces the estimated model
% sim.SetParam = [sim.SetParam;
%                 {'rhor', sim.Rule.rhor;
%                  'phipi', sim.Rule.phipi;
%                  'phix', sim.Rule.phix;
%                  'phidx', sim.Rule.phidx;
%                 }];


% rncb is zero, rn or rn5y depending on the model version (EstName)
sim.addrule(0); % rulenorn
sim.addrule(1); % rulern: responds to rncb

sim.Pols2Show = {'rulern','rulenorn','opt'};
sim.ShowCompare = 1;

sim.ForecastHorizon = '2030q4';
sim.ShockHorizon = '2027q1';
sim.PolStart = '2007q1';
sim.ShowTime = {'2007q1','2025q4'};
sim.ShowTick = {'2010q1','2015q1','2020q1','2025q1'};


sim.addfigpanel('panel',...
                {'Rshow','pishow',...
                 'xshow','rncbshow'},...
                {2,2},...
               'PaperSize', [6,4]);

sim.addfigpanel('rn',...
                {'rnshow','rn5yshow'},...
                {2,1});

% sim.addfigpanel('rncb',...
%                 {'rncbshow'},...
%                 {1,1});

sim.checkoptions
% vcdiary(sim.Name)
disp(sim)
fprintf('SetParam:\n'), disp(sim.SetParam)
fprintf('Rule:\n'), disp(sim.Rule)
fprintf('Welfare:\n'), disp(sim.WelfareCoef)

%% Run simulations
sim.prep
sim.run
% WP0 fixture: save ELB results and stop (no plots/reports)
fx = struct('States',sim.States,'RegIdx',sim.RegIdx,'ELBCheck',sim.ELBCheck,...
            'IRF',sim.IRF,'SDecomp',sim.SDecomp,'WelfareCE',sim.WelfareCE,...
            'WelfarePiE',sim.WelfarePiE,'Variance',sim.Variance,...
            'WelfareStatesCE',sim.WelfareStatesCE,'PolCheck',sim.PolCheck,...
            'EstDraws',sim.EstDraws,'PolList',{sim.PolList},'VarNames',{sim.Var.Names},...
            'ELB',sim.ELB,'CheckELB',sim.CheckELB);
save('wp0_simscen_fixture.mat','fx','-v7')
return
