function Mats = wp2hook_hbar(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2, post-solve): shift the first observable's constant by 1.
Mats.ObsEq.HBar(1) = Mats.ObsEq.HBar(1) + 1;
end
