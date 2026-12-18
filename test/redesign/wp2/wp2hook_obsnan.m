function Mats = wp2hook_obsnan(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2, post-solve): puts a NaN in ObsEq.H.
Mats.ObsEq.H(1,1) = NaN;
end
