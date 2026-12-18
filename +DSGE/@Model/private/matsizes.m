function sz = matsizes(Mats)
% matsizes  Sizes of the StateEq/ObsEq/AuxEq matrices, used by the pre/post
% solve stages to check that hooks only edit rows (redesign WP2).
sz = struct;
blk = {'StateEq','ObsEq','AuxEq'};
for b=1:numel(blk)
    if isfield(Mats,blk{b}) && isstruct(Mats.(blk{b}))
        f = fieldnames(Mats.(blk{b}));
        for k=1:numel(f)
            sz.(blk{b}).(f{k}) = size(Mats.(blk{b}).(f{k}));
        end
    end
end
end
