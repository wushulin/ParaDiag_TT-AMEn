function out=append_tt_rank_statistics(out,source)
%APPEND_TT_RANK_STATISTICS Add per-block maximum-rank statistics to a compact table.
% Each row of source must correspond to the same row of out. Missing source
% statistics remain NaN; they cannot be inferred from an aggregate maximum.
names={'tt_rank_max','tt_rank_min','tt_rank_median','tt_rank_p90', ...
    'tt_rank_full_fraction'};
if height(out)~=height(source)
    error('TTAMEN:RankTableRows','Rank-statistics rows must match the output rows.');
end
for k=1:numel(names)
    name=names{k};
    if ismember(name,source.Properties.VariableNames)
        out.(name)=source.(name);
    elseif ~ismember(name,out.Properties.VariableNames)
        out.(name)=nan(height(out),1);
    end
end
other=setdiff(out.Properties.VariableNames,names,'stable');
if ismember('tt_rank_max',other), error('TTAMEN:RankTableSchema','Unexpected rank schema.'); end
original=out.Properties.VariableNames;
anchor=find(strcmp(original,'tt_rank_max'),1);
before=original(1:anchor-1); before=setdiff(before,names,'stable');
after=setdiff(other,before,'stable');
out=out(:,[before,names,after]);
end
