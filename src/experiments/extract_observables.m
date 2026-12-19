function obs = extract_observables(problem,solution,sequential)
%EXTRACT_OBSERVABLES Extracts receiver signals, representative-time slices, and medium slices.
% Save receiver traces and spatial slices.

obs = struct('receiver_time',[],'receiver_points_requested',[], ...
    'receiver_points_actual',[],'receiver_aao',[],'receiver_sequential',[], ...
    'receiver_relative_error',NaN,'snapshot_times',[], ...
    'snapshot_slices',[],'slice_axis','','slice_coordinate',NaN, ...
    'active_slice_mask',[],'coefficient_slice',[]);
if isempty(problem.data.receiver_points), return; end

U = reshape(real(solution),problem.Ns,problem.Nt);
if isempty(sequential), Useq = []; else, Useq = real(sequential); end
[indices,actual] = receiver_indices(problem,problem.data.receiver_points);
obs.receiver_time = (1:problem.Nt)*problem.tau;
obs.receiver_points_requested = problem.data.receiver_points;
obs.receiver_points_actual = actual;
obs.receiver_aao = U(indices,:);
if ~isempty(Useq)
    obs.receiver_sequential = Useq(indices,:);
    obs.receiver_relative_error = norm(obs.receiver_aao-obs.receiver_sequential,'fro')/ ...
        max(norm(obs.receiver_sequential,'fro'),realmin);
end

if isempty(problem.embedding), Ubg = U; else, Ubg = problem.embedding*U; end
U4 = reshape(Ubg,problem.N,problem.N,problem.N,problem.Nt);
snapIndex = arrayfun(@(t) max(1,min(problem.Nt,round(t/problem.tau))), ...
    problem.data.snapshot_times);
obs.snapshot_times = snapIndex*problem.tau;
[~,mid] = min(abs(problem.x-0.5));
if strcmp(problem.kind,'E2_lprism_impulse')
    obs.slice_axis = 'z'; obs.slice_coordinate = problem.x(mid);
    obs.snapshot_slices = squeeze(U4(:,:,mid,snapIndex));
    mask3 = reshape(problem.active_indicator,problem.N,problem.N,problem.N);
    obs.active_slice_mask = mask3(:,:,mid);
else
    obs.slice_axis = 'y'; obs.slice_coordinate = problem.x(mid);
    obs.snapshot_slices = squeeze(U4(:,mid,:,snapIndex));
    obs.active_slice_mask = true(problem.N);
    if isfield(problem,'coefficient_values')
        obs.coefficient_slice = squeeze(problem.coefficient_values(:,mid,:));
    end
end
end

function [indices,actual] = receiver_indices(problem,requested)
% Find the active node closest to a specified physical coordinate.
[X,Y,Z] = ndgrid(problem.x,problem.x,problem.x);
coords = [X(:),Y(:),Z(:)];
if ~isempty(problem.restriction), coords = coords(problem.active_index,:); end
indices = zeros(size(requested,1),1); actual = zeros(size(requested));
for q = 1:size(requested,1)
    [~,indices(q)] = min(sum((coords-requested(q,:)).^2,2));
    actual(q,:) = coords(indices(q),:);
end
end
