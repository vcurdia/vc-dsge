function sz = matsizes(Mats)
% matsizes  Size, class and realness of every StateEq/ObsEq/AuxEq matrix,
% used by the pre/post solve stages to check that a hook kept the layout
% (redesign WP2). It cannot tell row edits from column edits, and a hook
% that adds or removes a field is reported as a layout change.
sz = struct;
blk = {'StateEq','ObsEq','AuxEq'};
for b=1:numel(blk)
    if isfield(Mats,blk{b}) && isstruct(Mats.(blk{b}))
        f = fieldnames(Mats.(blk{b}));
        for k=1:numel(f)
            v = Mats.(blk{b}).(f{k});
            sz.(blk{b}).(f{k}) = {size(v),class(v),issparse(v),isreal(v)};
        end
    end
end
end
