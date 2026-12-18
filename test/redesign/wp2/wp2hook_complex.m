function Mats = wp2hook_complex(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2, post-solve): illegal, makes ObsEq.H complex.
Mats.ObsEq.H(1,1) = Mats.ObsEq.H(1,1) + 1i;
end
