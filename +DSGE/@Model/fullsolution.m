function Mats = fullsolution(obj,Mats)

% fullsolution
%
% Stage 6 of solveree: the solution for all variables (states, then
% observables, then auxiliary variables), in Mats.gbar, Mats.g1, Mats.g2:
%     g1 = [G1 0; H*G1 0; Phi*G1 0],  g2 = [G2; H*G2; Phi*G2]
%
% See also: DSGE.Model.solveree
%
% Created: 2026-12-17 (redesign WP2; code moved verbatim from solveree)

nvarnew = obj.Var.N-obj.StateVar.N;
Mats.gbar = Mats.REE.GBar;
Mats.g1 = [Mats.REE.G1,zeros(obj.StateVar.N,nvarnew)];
Mats.g2 = Mats.REE.G2;
if obj.ObsVar.N>0
    Mats.gbar = [Mats.gbar;
                 Mats.ObsEq.HBar];
    Mats.g1 = [Mats.g1;
               Mats.ObsEq.H*Mats.REE.G1,zeros(obj.ObsVar.N,nvarnew)];
    Mats.g2 = [Mats.g2;
               Mats.ObsEq.H*Mats.REE.G2];
end
if obj.AuxVar.N>0
    Mats.gbar = [Mats.gbar;
                 Mats.AuxEq.PhiBar];
    Mats.g1 = [Mats.g1;
               Mats.AuxEq.Phi*Mats.REE.G1,zeros(obj.AuxVar.N,nvarnew)];
    Mats.g2 = [Mats.g2;
               Mats.AuxEq.Phi*Mats.REE.G2];
end
end
