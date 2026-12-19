function d=tt_block_statistics(blocks,N,Ntensor,Nactive)
%TT_BLOCK_STATISTICS Rank distribution and complete Step-(b) TT storage.
d=empty_stats();
accepted=blocks.success & isfinite(blocks.accepted_rank) & ...
    isfinite(blocks.accepted_solution_storage);
if ~any(accepted), return; end
ranks=blocks.accepted_rank(accepted);
d.rank_min=min(ranks);
d.rank_median=median(ranks);
d.rank_p90=deterministic_quantile(ranks,.90);
d.rank_max=max(ranks);
d.rank_ge_half_fraction=mean(ranks>=N/2);
d.rank_full_fraction=mean(ranks>=N);

ids=unique(blocks.outer_iteration(accepted));
storage=nan(numel(ids),1); bg=storage; active=storage;
for k=1:numel(ids)
    use=accepted & blocks.outer_iteration==ids(k);
    count=nnz(use);
    storage(k)=sum(blocks.accepted_solution_storage(use));
    bg(k)=count*Ntensor/storage(k);
    active(k)=count*Nactive/storage(k);
end
d.application_storage_peak_entries=max(storage);
d.application_storage_p90_entries=deterministic_quantile(storage,.90);
d.application_storage_median_entries=median(storage);
d.application_storage_peak_bytes=16*d.application_storage_peak_entries;
d.application_storage_p90_bytes=16*d.application_storage_p90_entries;
d.application_storage_median_bytes=16*d.application_storage_median_entries;
d.application_compression_bg=[min(bg),median(bg),max(bg)];
d.application_compression_active=[min(active),median(active),max(active)];
end

function d=empty_stats()
d=struct('rank_min',NaN,'rank_median',NaN,'rank_p90',NaN,'rank_max',NaN, ...
    'rank_ge_half_fraction',NaN,'rank_full_fraction',NaN, ...
    'application_storage_peak_entries',NaN, ...
    'application_storage_p90_entries',NaN, ...
    'application_storage_median_entries',NaN, ...
    'application_storage_peak_bytes',NaN, ...
    'application_storage_p90_bytes',NaN, ...
    'application_storage_median_bytes',NaN, ...
    'application_compression_bg',[NaN,NaN,NaN], ...
    'application_compression_active',[NaN,NaN,NaN]);
end
