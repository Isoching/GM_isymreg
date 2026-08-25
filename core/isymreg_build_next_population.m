function isr = isymreg_build_next_population(isr)

population_size = isr.runcontrol.pop_size;
new_population = cell(population_size,1);
environmental_selection = isr.selection.environmental.enable;
if environmental_selection
    offspring_count = population_size;
    elite_count = 0;
else
    offspring_count = floor((1 - isr.selection.elite_fraction) * population_size);
    elite_count = population_size - offspring_count;
end
mutation_probability = isr.operators.mutation.p_mutate;
direct_probability = isr.operators.directrepro.p_direct;
mutation_or_direct_probability = mutation_probability + direct_probability;
adaptive_operators = isr.evolution.operator_adaptation.enable;
[parent_islands,offspring_islands] = resolve_island_assignments( ...
    isr,population_size,offspring_count);
new_lineage = repmat({empty_lineage},population_size,1);
if adaptive_operators
    isr = initialize_operator_state(isr);
end

if isr.runcontrol.usecache
    remove(isr.fitness.cache,isr.fitness.cache.keys);
end

isr.state.count = isr.state.count + 1;
build_count = 0;
discard_count = 0;

while build_count < offspring_count
    first_index = build_count + 1;
    cached_data = [];
    target_island = offspring_islands(first_index);
    isr.state.active_parent_pool = find(parent_islands == target_island);
    available_slots = consecutive_island_slots( ...
        offspring_islands,first_index,offspring_count);

    requested_mutation_type = [];
    if adaptive_operators
        [choice,~,isr.state.operator_adaptation] = isymreg_choose_operator( ...
            isr.state.operator_adaptation,{},isr.state.count-1,target_island);
        operator = choice.operator;
        requested_mutation_type = choice.mutation_type;
    else
        event_probability = rand;
        if event_probability < mutation_probability
            operator = 'mutation';
        elseif event_probability < mutation_or_direct_probability
            operator = 'reproduction';
        else
            operator = 'crossover';
        end
    end

    if strcmp(operator,'mutation')
        event_type = 1;
        [individual,parent_indices,mutation_type] = ...
            isymreg_create_mutation_offspring(isr,requested_mutation_type);
        offspring = {individual};
    elseif strcmp(operator,'reproduction')
        event_type = 2;
        [individual,cached_data,parent_indices] = ...
            isymreg_create_reproduction_offspring(isr);
        offspring = {individual};
        mutation_type = 0;
    else
        event_type = 3;
        [offspring,parent_indices] = ...
            isymreg_create_crossover_offspring(isr,available_slots);
        mutation_type = 0;
    end

    last_index = first_index + numel(offspring) - 1;
    new_population(first_index:last_index,1) = offspring(:);
    parent_hashes = resolve_parent_hashes(isr,parent_indices);
    lineage = struct('operator',operator,'mutation_type',mutation_type, ...
        'parent_hashes',{parent_hashes},'generation',isr.state.count-1, ...
        'island',target_island);
    new_lineage(first_index:last_index) = repmat({lineage},numel(offspring),1);
    build_count = last_index;

    [isr,discard,discard_count] = isymreg_check_evolution_rules( ...
        isr,offspring,discard_count);

    if discard
        build_count = first_index - 1;
    elseif event_type == 2 && isr.runcontrol.usecache && ~environmental_selection
        isr.fitness.cache(build_count) = cached_data;
    end
end

[isr,new_population] = isymreg_apply_elitism( ...
    isr,new_population,offspring_count,elite_count);
[isr,new_population,new_lineage] = isymreg_apply_diversity_recovery( ...
    isr,new_population,new_lineage,offspring_count,offspring_islands);
isr.pop = new_population;
if environmental_selection
    isr = clear_population_metadata(isr);
end
isr.state.parent_island_assignments = parent_islands;
isr.state.offspring_island_assignments = offspring_islands;
isr.state.offspring_genetic_lineage = new_lineage(1:offspring_count);
isr.state.population_lineage = new_lineage;
isr.fitness.lineage = new_lineage;
isr.state = remove_state_field(isr.state,'active_parent_pool');

end

function [parent_assignments,offspring_assignments] = ...
        resolve_island_assignments(isr,population_size,offspring_count)

parent_assignments = ones(population_size,1);
offspring_assignments = ones(offspring_count,1);
settings = isr.evolution.islands;
if ~settings.enable
    return;
end
if isfield(isr.state,'island_assignments') && ...
        numel(isr.state.island_assignments) == population_size
    candidate = reshape(double(isr.state.island_assignments),[],1);
    if all(isfinite(candidate)) && all(candidate >= 1) && ...
            all(candidate <= settings.count) && all(mod(candidate,1) == 0)
        parent_assignments = candidate;
    else
        parent_assignments = balanced_assignments(population_size,settings.count);
    end
else
    parent_assignments = balanced_assignments(population_size,settings.count);
end
if offspring_count == population_size
    offspring_assignments = parent_assignments;
else
    offspring_assignments = balanced_assignments(offspring_count,settings.count);
end

end

function assignments = balanced_assignments(population_size,island_count)

base_size = floor(population_size/island_count);
extra_count = mod(population_size,island_count);
sizes = base_size*ones(1,island_count);
sizes(1:extra_count) = sizes(1:extra_count)+1;
assignments = zeros(population_size,1);
first_index = 1;
for island_index = 1:island_count
    last_index = first_index+sizes(island_index)-1;
    assignments(first_index:last_index) = island_index;
    first_index = last_index+1;
end

end

function count = consecutive_island_slots(assignments,first_index,total_count)

target = assignments(first_index);
last_index = first_index;
while last_index < total_count && assignments(last_index+1) == target
    last_index = last_index+1;
end
count = last_index-first_index+1;

end

function hashes = resolve_parent_hashes(isr,parent_indices)

parent_indices = reshape(parent_indices,1,[]);
hashes = cell(1,numel(parent_indices));
for parent_position = 1:numel(parent_indices)
    parent_index = parent_indices(parent_position);
    if isfield(isr.fitness,'hashes') && ...
            numel(isr.fitness.hashes) == numel(isr.pop)
        candidate = isr.fitness.hashes{parent_index};
    else
        candidate = '';
    end
    if isstring(candidate) && isscalar(candidate)
        candidate = char(candidate);
    end
    if ~ischar(candidate) || isempty(candidate)
        coefficients = [];
        if isfield(isr.fitness,'returnvalues') && ...
                numel(isr.fitness.returnvalues) >= parent_index
            coefficients = isr.fitness.returnvalues{parent_index};
        end
        candidate = isymreg_model_signature( ...
            isr.pop{parent_index},coefficients,isr);
    end
    hashes{parent_position} = candidate;
end

end

function isr = initialize_operator_state(isr)

if isfield(isr.state,'operator_adaptation') && ...
        isstruct(isr.state.operator_adaptation) && ...
        isscalar(isr.state.operator_adaptation)
    return;
end
settings = isr.evolution.operator_adaptation;
state.operator_probabilities = [isr.operators.mutation.p_mutate ...
    isr.operators.crossover.p_cross isr.operators.directrepro.p_direct];
state.mutation_probabilities = isr.operators.mutation.mutate_par;
state.minimum_operator_probability = settings.minimum_operator_probability;
state.minimum_mutation_probability = settings.minimum_mutation_probability;
[state,~] = isymreg_update_operator_adaptation( ...
    state,struct('operator',{},'mutation_type',{}),[],settings);
isr.state.operator_adaptation = state;

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end

function state = remove_state_field(state,name)

if isfield(state,name)
    state = rmfield(state,name);
end

end

function isr = clear_population_metadata(isr)

fitness_fields = {'objectives','objective_names','objective_directions', ...
    'objectives_normalized','constraint_violation','violation','violations', ...
    'hashes','model_hashes','population_hashes','lineage','pareto_rank', ...
    'crowding_distance','nodecount','node_count'};
present = fitness_fields(isfield(isr.fitness,fitness_fields));
if ~isempty(present)
    isr.fitness = rmfield(isr.fitness,present);
end
if isfield(isr,'state') && isstruct(isr.state)
    state_fields = {'population_hashes','population_lineage','population_details'};
    present = state_fields(isfield(isr.state,state_fields));
    if ~isempty(present)
        isr.state = rmfield(isr.state,present);
    end
end

end
