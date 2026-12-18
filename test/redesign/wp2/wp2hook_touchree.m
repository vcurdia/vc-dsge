function Mats = wp2hook_touchree(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2, post-solve): illegal, edits the REE.
Mats.REE.G1(1,1) = Mats.REE.G1(1,1) + 1;
end
