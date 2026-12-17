function Mats = mats_mydsge(x,varargin)

% Created: 2026/12/17 14:43:51s

% options
op.FID = 1;
op.Verbose = 0;
op = updateoptions(op,varargin{:});

% Initiate Status
Mats.Status = 1;
Mats.StatusMessage = '';

% Map parameters
beta = x(1);
omega = x(2);
xi = x(3);
eta = x(4);
zeta = x(5);
rho = x(6);
phipi = x(7);
phix = x(8);
pistar = x(9);
ra = x(10);
gammaa = x(11);
rhodelta = x(12);
rhogamma = x(13);
rhou = x(14);
sigmadelta = x(15);
sigmagamma = x(16);
sigmau = x(17);
sigmai = x(18);
Mats.Param = x;

% Initialize composite parameters
rA = [];
rB = [];
gamma = [];
r = [];
phigammatil = [];
etagammatil = [];
phigamma = [];
etagamma = [];

% NumSolve parameters
function f=NumSolveEq(x)
    for jx=1:size(x,2)
        rA = x(1,jx);
        rB = x(2,jx);
        EvalCompositeParam
        f(1,jx) = (rA+rB)/2-r;
        f(2,jx) = rA+0.5/400-rB;
    end
end
NumSolveGuess = [...
    1.0000000000000000;
    1.0000000000000000;
    ];
NumSolveOptions = optimoptions(@fsolve);
NumSolveOptions.Display = 'off';
[NumSolveSolution,NumSolveResidual,NumSolveRC,NumSolveOutput] = fsolve(@NumSolveEq,NumSolveGuess,NumSolveOptions);
Mats.NumSolveParamRC = NumSolveRC;
if NumSolveRC~=1
    Mats.Status = 0;
    Mats.StatusMessage = [Mats.StatusMessage,'NumSolveParam solution not normal.'];
    if op.Verbose
        fprintf(op.FID,'Warning: NumSolveParam solution not normal.\n');
    end
end
rA = NumSolveSolution(1);
rB = NumSolveSolution(2);

% Map composite parameters
function EvalCompositeParam 
    gamma = gammaa/400;
    r = ra/400;
    phigammatil = exp(gamma)/(exp(gamma)-beta*eta);
    etagammatil = exp(gamma)/(exp(gamma)-eta);
    phigamma = phigammatil*etagammatil;
    etagamma = eta/exp(gamma);
end 
Mats.AuxParam = nan(8,1);
Mats.AuxParam(1) = rA;
Mats.AuxParam(2) = rB;
Mats.AuxParam(3) = gamma;
Mats.AuxParam(4) = r;
Mats.AuxParam(5) = phigammatil;
Mats.AuxParam(6) = etagammatil;
Mats.AuxParam(7) = phigamma;
Mats.AuxParam(8) = etagamma;
if ~all(isreal(Mats.AuxParam))
    Mats.Status = 0;
    Mats.StatusMessage = 'Auxiliary parameters with no-real values.';
    return
end


% Observation equations
ObsEq.HBar = [...
     gammaa;
     pistar;
     pistar + ra;
    ];
ObsEq.H = [...
     0, 400, 0, 0, 0, 0, 0, 0, 0, 400, 0, -400, 0;
     0, 0, 0, 400, 0, 0, 0, 0, 0, 0, 0, 0, 0;
     0, 0, 0, 0, 400, 0, 0, 0, 0, 0, 0, 0, 0;
    ];
Mats.ObsEq = ObsEq;

% State equation matrices
StateEq.GammaBar = [...
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    0;
    ];

StateEq.Gamma0 = [...
    -1, 0, 0, -1/phigamma, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, beta*etagamma, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, -1, 1/omega, 1/omega, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, -beta*etagamma*phigamma, (beta*etagamma)/(beta*etagamma - 1), -beta*etagamma*phigamma, 0, 0, 0;
    0, 0, -beta, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    ];

StateEq.Gamma1 = [...
    -1, 0, 0, 0, -1/phigamma, 0, 1/phigamma, 0, 0, 0, 0, 0, 0;
    -1, 0, 0, 0, 0, beta*etagamma^2 + 1, 0, 0, 0, 0, 0, -etagamma, etagamma;
    0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 1/omega, -1, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, - omega - phigamma*(beta*etagamma^2 + 1), 0, -etagamma*phigamma, 0, 0, etagamma*phigamma;
    phigamma*xi, 0, -1, 0, 0, omega*xi, 0, 0, 0, 0, 1, 0, 0;
    0, 0, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, -phipi*(rho - 1), -1, -(phix*(rho - 1))/4, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1;
    ];

StateEq.Gamma4 = [...
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, -zeta, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, rho, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, rhodelta, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, rhogamma, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, rhou, 0, 0;
    0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0;
    ];

StateEq.Gamma2 = [...
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, sigmai/400;
    sigmadelta/400, 0, 0, 0;
    0, sigmagamma/400, 0, 0;
    0, 0, sigmau/400, 0;
    0, 0, 0, 0;
    0, 0, 0, 0;
    ];

StateEq.Gamma3 = eye(13);

cv = (all(StateEq.Gamma0(1:13,:)==0,2)~=0);
StateEq.Gamma0(cv,:) = -StateEq.Gamma1(cv,:);
StateEq.Gamma1(cv,:) = StateEq.Gamma4(cv,:);
StateEq.Gamma3(:,cv) = [];
if ~all(all(StateEq.Gamma4(~cv,:)==0,2))
    error('Incorrect system reduction')
end

StateEq = rmfield(StateEq,'Gamma4');
Mats.StateEq = StateEq;

% Auxiliary equations matrices
AuxEq.PhiBar = [...
     pistar/400 + ra/400;
    ];

AuxEq.Phi = [...
     0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0;
    ];

Mats.AuxEq = AuxEq;
end
