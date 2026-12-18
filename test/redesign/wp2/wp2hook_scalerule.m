function Mats = wp2hook_scalerule(obj,x,Mats,op) %#ok<INUSD>
% Test hook (WP2): multiply the policy-rule row (the row loaded by shock
% 'ei') of every StateEq matrix by 2. Leaves the REE unchanged.
iEi = strcmp(obj.ShockVar.Names,'ei');
r = find(Mats.StateEq.Gamma2(:,iEi)~=0);
f = {'Gamma0','Gamma1','GammaBar','Gamma2','Gamma3'};
for k=1:numel(f), Mats.StateEq.(f{k})(r,:) = 2*Mats.StateEq.(f{k})(r,:); end
end
