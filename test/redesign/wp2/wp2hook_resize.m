function Mats = wp2hook_resize(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2): illegal, adds a column.
Mats.StateEq.Gamma0(:,end+1) = 0;
end
