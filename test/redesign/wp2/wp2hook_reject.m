function Mats = wp2hook_reject(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2): reject the draw.
Mats.Status = 0;
Mats.StatusMessage = 'rejected by wp2hook_reject';
end
