function d=analyze_block_compressibility(p,W,tol,outerIteration)
%ANALYZE_BLOCK_COMPRESSIBILITY Spatial TT unfoldings of directly solved blocks.
% W contains one column per temporal mode, not a space-time TT tensor.
if nargin<4, outerIteration=1; end
assert(isscalar(outerIteration) && outerIteration>=1 && outerIteration==fix(outerIteration));
assert(isequal(size(W),[p.Ns,p.Nt]));
assert(numel(p.modes)==3 && all(p.modes==p.N));
assert(tol>0 && tol<1);
N=p.N; records=table(); spectra=table(); ranks=zeros(p.Nt,2); errors=zeros(p.Nt,1);
for n=1:p.Nt
 w=W(:,n); wn=norm(w);
 s1=svd(reshape(w,N,N^2),'econ'); s2=svd(reshape(w,N^2,N),'econ');
 if wn>0
  s1=s1/s1(1); s2=s2/s2(1);
 else
  s1=zeros(N,1); s2=s1;
 end
 tensor=tt_tensor(w,tol,p.modes); wr=full(tensor);
 errors(n)=norm(w-wr(:))/max(wn,realmin);
 assert(errors(n)<=tol*(1+1e-8),'CODE3:CompressionTolerance','TT truncation failed.');
 ranks(n,:)=tensor.r(2:3).';
 records=[records;table(n,wn,errors(n),max(tensor.r),tt_storage_count(tensor),numel(w), ...
  'VariableNames',{'block','solution_norm','relative_compression_error','max_tt_rank','tt_entries','dense_entries'})]; %#ok<AGROW>
 spectra=[spectra;table(repmat(n,N,1),(1:N)',s1,s2,'VariableNames', ...
  {'block','singular_index','unfolding_1_normalized','unfolding_2_normalized'})]; %#ok<AGROW>
end
d=struct('records',records,'spectra',spectra, ...
 'ranks',table((1:p.Nt)',ranks(:,1),ranks(:,2),errors,'VariableNames', ...
 {'block','rank_1','rank_2','relative_compression_error'}));
d.records.outer_iteration=repmat(outerIteration,height(d.records),1);
d.spectra.outer_iteration=repmat(outerIteration,height(d.spectra),1);
d.ranks.outer_iteration=repmat(outerIteration,height(d.ranks),1);
d.summary=struct('N',N,'Nt',p.Nt,'outer_iteration',outerIteration,'tt_svd_tolerance',tol, ...
 'tt_core_bytes',16*sum(records.tt_entries),'dense_bytes',16*sum(records.dense_entries), ...
 'storage_percent',100*sum(records.tt_entries)/sum(records.dense_entries), ...
 'max_relative_error',max(errors),'max_rank',max(records.max_tt_rank), ...
 'median_rank',median(records.max_tt_rank));
end
