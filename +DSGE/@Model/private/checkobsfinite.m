function Mats = checkobsfinite(Mats,op)
% checkobsfinite  NaN/Inf check of the ObsEq/AuxEq matrices after a
% PreSolveFcn/PostSolveFcn hook (redesign WP2): sets Mats.Status = 0
% instead of letting NaNs reach the likelihood with Status = 1.
blk = {'ObsEq','AuxEq'};
for b=1:numel(blk)
    if isfield(Mats,blk{b}) && isstruct(Mats.(blk{b}))
        f = fieldnames(Mats.(blk{b}));
        for k=1:numel(f)
            v = Mats.(blk{b}).(f{k});
            if isnumeric(v) && ~all(isfinite(v(:)))
                Mats.Status = 0;
                Mats.StatusMessage = sprintf('%s.%s contains NAN or INF elements.',blk{b},f{k});
                if op.Verbose
                    fprintf(op.FID,'Warning: %s\n',Mats.StatusMessage);
                end
                return
            end
        end
    end
end
end
