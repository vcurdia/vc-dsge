function h = wp0_matshash(m)
% wp0_matshash  SHA-256 of the solveree fields WP0 checks bitwise.
%
% SHA-256 over the raw bytes of the solveree outputs that the redesign must
% keep bitwise: Status, REE (G1, G2, GBar, eu), KF (StateVarBar,
% ObsVarBar, s00, sig00), g1, g2, gbar. Missing fields hash as empty.
md = java.security.MessageDigest.getInstance('SHA-256');
f = {{'Status'},{'REE','G1'},{'REE','G2'},{'REE','GBar'},{'REE','eu'},...
     {'KF','StateVarBar'},{'KF','ObsVarBar'},{'KF','s00'},{'KF','sig00'},...
     {'g1'},{'g2'},{'gbar'}};
for k=1:numel(f)
    v = [];
    try v = getfield(m,f{k}{:}); catch, end %#ok<GFLD>
    v = double(v);
    md.update(typecast(int32(size(v)),'int8'));
    if ~isempty(v), md.update(typecast(v(:),'int8')); end
end
h = lower(reshape(dec2hex(typecast(md.digest(),'uint8'))',1,[]));
end
