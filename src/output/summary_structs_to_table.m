function data=summary_structs_to_table(summaries)
%SUMMARY_STRUCTS_TO_TABLE Convert scalar run summaries to a table.
for k=1:numel(summaries)
    names=fieldnames(summaries(k));
    for q=1:numel(names)
        value=summaries(k).(names{q});
        if ischar(value)
            if isempty(value), value=""; else, value=string(value); end
            summaries(k).(names{q})=value;
        end
    end
end
data=struct2table(summaries);
end
