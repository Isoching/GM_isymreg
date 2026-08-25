function [selected,diagnostics] = isymreg_environmental_select( ...
        parents,offspring,target_size,options)

if nargin < 4 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidEnvironmentalOptions', ...
        'Environmental selection options must be a scalar structure.');
end

combined = isymreg_concatenate_populations(parents,offspring);
candidate_count = numel(combined.records);
validateattributes(target_size,{'numeric'}, ...
    {'scalar','real','finite','integer','positive','<=',candidate_count});
options = complete_options(options);

[objectives,objective_names,objective_directions] = ...
    isymreg_objective_matrix(combined,options.objective_options);
base_violation = record_base_violation(combined.records);
[selection_violation,complexity_excess] = apply_complexity_limit( ...
    base_violation,reshape([combined.records.complexity],[],1),options);
pareto_options = struct('feasibility_tolerance',options.feasibility_tolerance);
[rank,crowding_distance,fronts,feasible,selection_violation] = ...
    isymreg_constrained_pareto_sort(objectives,selection_violation,pareto_options);

for record_index = 1:candidate_count
    combined.records(record_index).objectives = objectives(record_index,:);
    combined.records(record_index).constraint_violation = selection_violation(record_index);
    combined.records(record_index).details.base_constraint_violation = ...
        base_violation(record_index);
    combined.records(record_index).pareto_rank = rank(record_index);
    combined.records(record_index).crowding_distance = crowding_distance(record_index);
end
combined.objective_names = objective_names;
combined.objective_directions = objective_directions;
combined.objectives_normalized = true;
combined = isymreg_normalize_population_snapshot(combined,false);

[selected_indices,selection_front,partial_front] = select_fronts( ...
    combined.records,objectives,selection_violation,rank,crowding_distance, ...
    fronts,target_size);
selected = isymreg_subset_population(combined,selected_indices);
selected.source = 'isymreg_environmental_select';
selected.parent_source = combined.source;
selected.environmental_selection = struct( ...
    'target_size',target_size,'selected_indices',selected_indices, ...
    'selection_front',selection_front,'partial_front',partial_front);

diagnostics.candidate_count = candidate_count;
diagnostics.target_size = target_size;
diagnostics.selected_indices = selected_indices;
diagnostics.selected_hashes = {combined.records(selected_indices).hash}';
diagnostics.rank = rank;
diagnostics.crowding_distance = crowding_distance;
diagnostics.fronts = fronts;
diagnostics.feasible = feasible;
diagnostics.base_constraint_violation = base_violation;
diagnostics.constraint_violation = selection_violation;
diagnostics.complexity_excess = complexity_excess;
diagnostics.objectives = objectives;
diagnostics.objective_names = objective_names;
diagnostics.objective_directions = objective_directions;
diagnostics.selection_front = selection_front;
diagnostics.partial_front = partial_front;
diagnostics.component_sizes = combined.component_sizes;

end

function violation = record_base_violation(records)

violation = zeros(numel(records),1);
for record_index = 1:numel(records)
    details = records(record_index).details;
    if isfield(details,'base_constraint_violation') && ...
            isnumeric(details.base_constraint_violation) && ...
            isscalar(details.base_constraint_violation) && ...
            isreal(details.base_constraint_violation)
        violation(record_index) = details.base_constraint_violation;
    else
        violation(record_index) = records(record_index).constraint_violation;
    end
end

end

function options = complete_options(options)

defaults.feasibility_tolerance = 1e-12;
defaults.objective_options = struct;
defaults.complexity_soft_limit = Inf;
defaults.complexity_violation_scale = 1;
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.feasibility_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
if ~isstruct(options.objective_options) || ~isscalar(options.objective_options)
    error('ISYMREG:InvalidEnvironmentalOptions', ...
        'objective_options must be a scalar structure.');
end
if ~isnumeric(options.complexity_soft_limit) || ...
        ~isscalar(options.complexity_soft_limit) || ...
        ~isreal(options.complexity_soft_limit) || ...
        isnan(options.complexity_soft_limit) || options.complexity_soft_limit < 0
    error('ISYMREG:InvalidEnvironmentalOptions', ...
        'complexity_soft_limit must be a nonnegative scalar or Inf.');
end
validateattributes(options.complexity_violation_scale,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});

end

function [violation,excess] = apply_complexity_limit( ...
        violation,complexity,options)

violation = double(violation(:));
violation(~isfinite(violation)) = Inf;
violation = max(0,violation);
excess = zeros(size(complexity));
if isfinite(options.complexity_soft_limit)
    excess = max(0,double(complexity(:))-options.complexity_soft_limit);
    excess(~isfinite(excess)) = Inf;
    denominator = max(1,options.complexity_soft_limit);
    violation = violation+options.complexity_violation_scale*(excess/denominator);
end

end

function [selected_indices,selection_front,partial_front] = select_fronts( ...
        records,objectives,violation,rank,crowding_distance,fronts,target_size)

selected_indices = zeros(target_size,1);
selected_count = 0;
selection_front = 0;
partial_front = false;
for front_index = 1:numel(fronts)
    front = reshape(fronts{front_index},[],1);
    if isempty(front)
        continue;
    end
    order = deterministic_front_order(front,records,objectives, ...
        violation,rank,crowding_distance);
    ordered_front = front(order);
    remaining = target_size-selected_count;
    take_count = min(remaining,numel(ordered_front));
    selected_indices(selected_count+(1:take_count)) = ordered_front(1:take_count);
    selected_count = selected_count+take_count;
    selection_front = front_index;
    if take_count < numel(ordered_front)
        partial_front = true;
    end
    if selected_count == target_size
        break;
    end
end
if selected_count ~= target_size
    error('ISYMREG:EnvironmentalSelectionFailed', ...
        'Pareto fronts did not provide the requested population size.');
end

end

function order = deterministic_front_order(indices,records,objectives, ...
        violation,rank,crowding_distance)

candidate_count = numel(records);
hashes = reshape({records.hash},[],1);
[~,hash_order] = sort(hashes);
hash_rank = zeros(candidate_count,1);
hash_rank(hash_order) = 1:candidate_count;
complexity = reshape([records.complexity],[],1);
complexity(~isfinite(complexity)) = Inf;
original_index = reshape([records.original_index],[],1);
original_index(~isfinite(original_index)) = Inf;
safe_objectives = objectives;
safe_objectives(~isfinite(safe_objectives)) = Inf;
safe_violation = violation;
safe_violation(~isfinite(safe_violation)) = Inf;
safe_rank = rank;
safe_rank(~isfinite(safe_rank)) = Inf;
safe_crowding = crowding_distance;
safe_crowding(isnan(safe_crowding)) = -Inf;
keys = [safe_rank(indices) -safe_crowding(indices) ...
    safe_violation(indices) safe_objectives(indices,:) complexity(indices) ...
    hash_rank(indices) original_index(indices) indices];
[~,order] = sortrows(keys,1:size(keys,2));

end
