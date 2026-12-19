function meta=gmres_iteration_metadata(iter,restart,resvec)
%GMRES_ITERATION_METADATA Record GMRES solution and work iteration counts.
meta=struct('outer_iteration',NaN,'inner_iteration',NaN, ...
    'solution_iteration',NaN,'work_iterations',max(0,numel(resvec)-1), ...
    'resvec_length',numel(resvec));
if isempty(iter), return; end
if isscalar(iter)
    meta.inner_iteration=double(iter);
    meta.solution_iteration=meta.inner_iteration;
    return;
end
meta.outer_iteration=double(iter(1));
meta.inner_iteration=double(iter(2));
if meta.outer_iteration<=0
    meta.solution_iteration=meta.inner_iteration;
else
    meta.solution_iteration=(meta.outer_iteration-1)*restart+ ...
        meta.inner_iteration;
end
end
