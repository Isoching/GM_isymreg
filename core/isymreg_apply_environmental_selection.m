function isr = isymreg_apply_environmental_selection(isr,parent_snapshot)

if nargin < 2
    parent_snapshot = [];
end
settings = isr.selection.environmental;
if ~settings.enable
    return;
end

offspring_snapshot = isymreg_capture_population(isr);
offspring_snapshot = tag_population_origin(offspring_snapshot,'offspring');
options = struct('feasibility_tolerance',settings.feasibility_tolerance, ...
    'complexity_violation_scale',settings.complexity_violation_scale, ...
    'complexity_soft_limit',current_complexity_limit(isr));
if isempty(parent_snapshot)
    [selected,diagnostics] = rank_initial_population(offspring_snapshot,options);
    selected_assignments = [];
elseif isr.evolution.islands.enable
    parent_snapshot = tag_population_origin(parent_snapshot,'parent');
    [selected,diagnostics,selected_assignments] = ...
        isymreg_select_island_populations(parent_snapshot,offspring_snapshot, ...
        isr.state.parent_island_assignments, ...
        isr.state.offspring_island_assignments, ...
        isr.evolution.islands.count,options);
else
    parent_snapshot = tag_population_origin(parent_snapshot,'parent');
    [selected,diagnostics] = isymreg_environmental_select( ...
        parent_snapshot,offspring_snapshot,isr.runcontrol.pop_size,options);
    selected_assignments = [];
end

if ~isempty(parent_snapshot)
    isr = isymreg_update_adaptive_operators( ...
        isr,offspring_snapshot,selected);
end
isr = isymreg_restore_population(isr,selected);
if ~isempty(selected_assignments)
    isr.state.island_assignments = selected_assignments;
end
[control,control_diagnostics] = update_complexity_control(isr,selected);
isr.state.complexity_control = control;
isr.state.environmental_selection = diagnostics;
if ~isfield(isr.results,'environmental_selection') || ...
        ~isstruct(isr.results.environmental_selection)
    isr.results.environmental_selection = struct('history',{{}},'latest',struct);
end
isr.results.environmental_selection.history{end+1,1} = diagnostics;
isr.results.environmental_selection.latest = diagnostics;
isr.results.complexity_control = control;
isr.results.complexity_control.latest_diagnostics = control_diagnostics;

end

function snapshot = tag_population_origin(snapshot,origin)

for record_index = 1:numel(snapshot.records)
    snapshot.records(record_index).details.population_origin = origin;
    if strcmp(origin,'offspring')
        snapshot.records(record_index).details.genetic_offspring_index = ...
            record_index;
    else
        snapshot.records(record_index).details.genetic_offspring_index = 0;
    end
end
snapshot = isymreg_normalize_population_snapshot(snapshot,false);

end

function value = current_complexity_limit(isr)

value = Inf;
settings = isr.evolution.complexity_control;
if ~settings.enable
    return;
end
if isfield(isr.state,'complexity_control') && ...
        isstruct(isr.state.complexity_control) && ...
        isfield(isr.state.complexity_control,'soft_limit') && ...
        isnumeric(isr.state.complexity_control.soft_limit) && ...
        isscalar(isr.state.complexity_control.soft_limit)
    value = isr.state.complexity_control.soft_limit;
elseif ~isempty(settings.initial_limit)
    value = settings.initial_limit;
end

end

function [snapshot,diagnostics] = rank_initial_population(snapshot,options)

[objectives,names,directions] = isymreg_objective_matrix(snapshot);
records = snapshot.records;
base_violation = zeros(numel(records),1);
complexity = reshape([records.complexity],[],1);
for record_index = 1:numel(records)
    base_violation(record_index) = record_base_violation(records(record_index));
end
[selection_violation,complexity_excess] = apply_complexity_limit( ...
    base_violation,complexity,options);
pareto_options = struct('feasibility_tolerance',options.feasibility_tolerance);
[rank,crowding,fronts,feasible,selection_violation] = ...
    isymreg_constrained_pareto_sort(objectives,selection_violation,pareto_options);
for record_index = 1:numel(records)
    records(record_index).objectives = objectives(record_index,:);
    records(record_index).details.base_constraint_violation = ...
        base_violation(record_index);
    records(record_index).constraint_violation = selection_violation(record_index);
    records(record_index).pareto_rank = rank(record_index);
    records(record_index).crowding_distance = crowding(record_index);
end
snapshot.records = records;
snapshot.objective_names = names;
snapshot.objective_directions = directions;
snapshot.objectives_normalized = true;
snapshot.source = 'isymreg_rank_initial_population';
snapshot = isymreg_normalize_population_snapshot(snapshot,false);
diagnostics = struct('candidate_count',numel(records), ...
    'target_size',numel(records),'selected_indices',(1:numel(records))', ...
    'selected_hashes',{reshape({records.hash},[],1)},'rank',rank, ...
    'crowding_distance',crowding,'fronts',{fronts},'feasible',feasible, ...
    'base_constraint_violation',base_violation, ...
    'constraint_violation',selection_violation, ...
    'complexity_excess',complexity_excess,'objectives',objectives, ...
    'objective_names',{names},'objective_directions',directions, ...
    'selection_front',numel(fronts),'partial_front',false, ...
    'component_sizes',numel(records));

end

function value = record_base_violation(record)

value = record.constraint_violation;
if isfield(record.details,'base_constraint_violation') && ...
        isnumeric(record.details.base_constraint_violation) && ...
        isscalar(record.details.base_constraint_violation) && ...
        isreal(record.details.base_constraint_violation)
    value = record.details.base_constraint_violation;
end

end

function [violation,excess] = apply_complexity_limit(violation,complexity,options)

violation = max(0,double(violation(:)));
violation(~isfinite(violation)) = Inf;
excess = zeros(size(complexity));
if isfinite(options.complexity_soft_limit)
    excess = max(0,double(complexity(:))-options.complexity_soft_limit);
    excess(~isfinite(excess)) = Inf;
    denominator = max(1,options.complexity_soft_limit);
    violation = violation+options.complexity_violation_scale*(excess/denominator);
end

end

function [control,diagnostics] = update_complexity_control(isr,snapshot)

records = snapshot.records;
violation = reshape([records.constraint_violation],[],1);
rank = reshape([records.pareto_rank],[],1);
tolerance = isr.selection.environmental.feasibility_tolerance;
sample_indices = find(violation <= tolerance & rank == 1);
if isempty(sample_indices)
    sample_indices = find(isfinite([records.fitness]) & ...
        isfinite([records.complexity]));
end
if isempty(sample_indices)
    sample_indices = 1:numel(records);
end
fitness = reshape([records(sample_indices).fitness],[],1);
complexity = reshape([records(sample_indices).complexity],[],1);
finite = isfinite(fitness) & isfinite(complexity);
if any(finite)
    fitness = fitness(finite);
    complexity = complexity(finite);
end
if isr.fitness.minimisation
    [best_fitness,best_index] = min(fitness);
else
    [best_fitness,best_index] = max(fitness);
end
statistics = struct('complexity',complexity,'fitness',fitness, ...
    'best_fitness',best_fitness,'best_complexity',complexity(best_index), ...
    'generation',isr.state.count-1);
settings = isr.evolution.complexity_control;
settings.enabled = settings.enable;
settings.minimisation = isr.fitness.minimisation;
if isfield(isr.state,'complexity_control')
    previous = isr.state.complexity_control;
else
    previous = struct;
end
[control,diagnostics] = isymreg_update_complexity_control( ...
    previous,statistics,settings);
[control,diagnostics] = enforce_recovery_floor( ...
    control,diagnostics,isr.state.count-1);

end

function [control,diagnostics] = enforce_recovery_floor( ...
        control,diagnostics,generation)

diagnostics.recovery_floor_active = false;
diagnostics.recovery_floor = Inf;
diagnostics.recovery_until_generation = NaN;
if ~isfield(control,'recovery_floor') || ...
        ~isfield(control,'recovery_until_generation')
    return;
end
floor_value = control.recovery_floor;
until_generation = control.recovery_until_generation;
if isnumeric(floor_value) && isscalar(floor_value) && ...
        isreal(floor_value) && isfinite(floor_value) && ...
        isnumeric(until_generation) && isscalar(until_generation) && ...
        isreal(until_generation) && isfinite(until_generation) && ...
        generation <= until_generation
    control.soft_limit = max(control.soft_limit,floor_value);
    control.smoothed_target = max(control.smoothed_target,floor_value);
    diagnostics.soft_limit = control.soft_limit;
    diagnostics.smoothed_target = control.smoothed_target;
    diagnostics.exceedance_fraction = NaN;
    diagnostics.recovery_floor_active = true;
    diagnostics.recovery_floor = floor_value;
    diagnostics.recovery_until_generation = until_generation;
else
    control = rmfield(control,{'recovery_floor','recovery_until_generation'});
end

end
