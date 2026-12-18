function Mats = wp2hook_nan(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2): puts a NaN in Gamma1.
Mats.StateEq.Gamma1(1,1) = NaN;
end
