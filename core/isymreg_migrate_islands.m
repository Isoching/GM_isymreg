function [islands,diagnostics] = isymreg_migrate_islands(islands,options)

if nargin < 2 || isempty(options)
    options = struct;
end

islands = validate_islands(islands);
options = complete_options(options,islands);
island_count = numel(islands);
initial_sizes = arrayfun(@(island) numel(island.records),islands);
diagnostics.topology = options.topology;
diagnostics.attempted = 0;
diagnostics.accepted = 0;
diagnostics.skipped_duplicate = 0;
diagnostics.skipped_capacity = 0;
movement_template = struct('source_island',0,'destination_island',0, ...
    'source_index',0,'destination_index',0,'hash','');
movements = repmat(movement_template,island_count*options.migrant_count,1);
movement_count = 0;

if island_count < 2 || options.migrant_count == 0
    diagnostics.movements = movements([]);
    diagnostics.initial_sizes = initial_sizes;
    diagnostics.final_sizes = initial_sizes;
    return;
end

outgoing = cell(1,island_count);
outgoing_indices = cell(1,island_count);
for source_index = 1:island_count
    [outgoing{source_index},outgoing_indices{source_index}] = ...
        select_migrants(islands(source_index),options.migrant_count,options);
end

for source_index = 1:island_count
    destination_index = mod(source_index,island_count)+1;
    migrants = outgoing{source_index};
    source_record_indices = outgoing_indices{source_index};
    replaced_indices = zeros(1,numel(migrants));
    replaced_count = 0;

    for migrant_index = 1:numel(migrants)
        diagnostics.attempted = diagnostics.attempted+1;
        migrant = migrants(migrant_index);
        migrant_hash = normalize_hash(migrant.hash);
        destination_hashes = arrayfun( ...
            @(record) normalize_hash(record.hash),islands(destination_index).records, ...
            'UniformOutput',false);

        if any(strcmp(destination_hashes,migrant_hash))
            diagnostics.skipped_duplicate = diagnostics.skipped_duplicate+1;
            continue;
        end

        replacement_index = select_worst(islands(destination_index), ...
            replaced_indices(1:replaced_count),options);
        if isempty(replacement_index)
            diagnostics.skipped_capacity = diagnostics.skipped_capacity+1;
            continue;
        end

        migrant.details = migration_details(migrant.details,source_index, ...
            destination_index,options.generation);
        islands(destination_index).records(replacement_index) = migrant;
        replaced_count = replaced_count+1;
        replaced_indices(replaced_count) = replacement_index;
        diagnostics.accepted = diagnostics.accepted+1;
        movement_count = movement_count+1;
        movements(movement_count).source_island = source_index;
        movements(movement_count).destination_island = destination_index;
        movements(movement_count).source_index = source_record_indices(migrant_index);
        movements(movement_count).destination_index = replacement_index;
        movements(movement_count).hash = migrant_hash;
    end
end

for island_index = 1:island_count
    islands(island_index) = rerank_island(islands(island_index),options);
end

final_sizes = arrayfun(@(island) numel(island.records),islands);
if ~isequal(initial_sizes,final_sizes)
    error('ISYMREG:IslandPopulationChanged','Migration must preserve every island population size.');
end
diagnostics.movements = movements(1:movement_count);
diagnostics.initial_sizes = initial_sizes;
diagnostics.final_sizes = final_sizes;

end

function islands = validate_islands(islands)

if ~isstruct(islands) || isempty(islands) || ~isfield(islands,'records')
    error('ISYMREG:InvalidIslands','Islands must be a nonempty structure array containing candidate records.');
end

input_shape = size(islands);
normalized_islands = cell(1,numel(islands));
for island_index = 1:numel(islands)
    normalized_islands{island_index} = isymreg_normalize_population_snapshot( ...
        islands(island_index),false);
end
islands = reshape([normalized_islands{:}],input_shape);
islands = align_record_fields(islands);
islands = normalize_record_lineages(islands);
for island_index = 1:numel(islands)
    islands(island_index) = isymreg_normalize_population_snapshot( ...
        islands(island_index),false);
end

end

function islands = normalize_record_lineages(islands)

for island_index = 1:numel(islands)
    for record_index = 1:numel(islands(island_index).records)
        record = islands(island_index).records(record_index);
        [record.lineage,record.details] = standard_lineage( ...
            record.lineage,record.details);
        islands(island_index).records(record_index) = record;
    end
end

end

function islands = align_record_fields(islands)

names = {};
for island_index = 1:numel(islands)
    names = union(names,fieldnames(islands(island_index).records),'stable');
end
for island_index = 1:numel(islands)
    records = islands(island_index).records;
    for name_index = 1:numel(names)
        name = names{name_index};
        if ~isfield(records,name)
            [records.(name)] = deal([]);
        end
    end
    islands(island_index).records = orderfields(records,names);
end

end

function options = complete_options(options,islands)

if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidMigrationOptions','Migration options must be a scalar structure.');
end
if (~isfield(options,'minimisation') || isempty(options.minimisation)) && ...
        isfield(options,'fitness_minimisation') && ...
        ~isempty(options.fitness_minimisation)
    options.minimisation = options.fitness_minimisation;
end
defaults.topology = 'ring';
defaults.migrant_count = 1;
defaults.generation = max(arrayfun(@island_generation,islands));
defaults.feasibility_tolerance = 1e-12;
defaults.minimisation = [];
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

if isstring(options.topology) && isscalar(options.topology)
    options.topology = char(options.topology);
end
if ~ischar(options.topology) || ~strcmpi(strtrim(options.topology),'ring')
    error('ISYMREG:InvalidMigrationTopology','Only ring migration is supported.');
end
options.topology = 'ring';
validateattributes(options.migrant_count,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(options.generation,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(options.feasibility_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
if ~isempty(options.minimisation)
    if ~(islogical(options.minimisation) || isnumeric(options.minimisation)) || ...
            ~isscalar(options.minimisation) || ...
            ~isfinite(double(options.minimisation)) || ...
            ~ismember(double(options.minimisation),[0 1])
        error('ISYMREG:InvalidMigrationOptions', ...
            'minimisation must be an empty value or a logical scalar.');
    end
    options.minimisation = logical(options.minimisation);
end

end

function generation = island_generation(island)

generation = 0;
if isfield(island,'generation') && isnumeric(island.generation) && ...
        isscalar(island.generation) && isfinite(island.generation)
    generation = island.generation;
end

end

function [migrants,indices] = select_migrants(island,migrant_count,options)

records = island.records;
order = rank_order(records,false,resolve_minimisation(island,options));
selected = zeros(1,min(migrant_count,numel(records)));
selected_count = 0;
seen_hashes = cell(1,numel(selected));

for order_index = 1:numel(order)
    candidate_index = order(order_index);
    candidate_hash = normalize_hash(records(candidate_index).hash);
    if any(strcmp(seen_hashes(1:selected_count),candidate_hash))
        continue;
    end
    selected_count = selected_count+1;
    selected(selected_count) = candidate_index;
    seen_hashes{selected_count} = candidate_hash;
    if selected_count == numel(selected)
        break;
    end
end

indices = selected(1:selected_count);
migrants = records(indices);

end

function index = select_worst(island,excluded_indices,options)

records = island.records;
order = rank_order(records,true,resolve_minimisation(island,options));
order(ismember(order,excluded_indices)) = [];
if isempty(order)
    index = [];
else
    index = order(1);
end

end

function order = rank_order(records,worst_first,minimisation)

record_count = numel(records);
rank = zeros(record_count,1);
crowding = zeros(record_count,1);
fitness = zeros(record_count,1);

for record_index = 1:record_count
    rank(record_index) = numeric_field(records(record_index), ...
        {'pareto_rank','rank'},Inf);
    crowding(record_index) = numeric_field(records(record_index), ...
        {'crowding_distance','crowding'},0);
    fitness(record_index) = numeric_field(records(record_index),{'fitness'},Inf);
end

rank(isnan(rank)) = Inf;
crowding(isnan(crowding)) = -Inf;
fitness = direction_value(minimisation)*fitness;
fitness(~isfinite(fitness)) = Inf;
indices = (1:record_count)';
if worst_first
    keys = [-rank crowding -fitness indices];
else
    keys = [rank -crowding fitness indices];
end
[~,order] = sortrows(keys,[1 2 3 4]);

end

function minimisation = resolve_minimisation(island,options)

if ~isempty(options.minimisation)
    minimisation = options.minimisation;
    return;
end
minimisation = true;
if isfield(island,'fitness_minimisation') && ...
        (islogical(island.fitness_minimisation) || ...
        isnumeric(island.fitness_minimisation)) && ...
        isscalar(island.fitness_minimisation) && ...
        isfinite(double(island.fitness_minimisation)) && ...
        ismember(double(island.fitness_minimisation),[0 1])
    minimisation = logical(island.fitness_minimisation);
end

end

function value = direction_value(minimisation)

if minimisation
    value = 1;
else
    value = -1;
end

end

function island = rerank_island(island,options)

island = isymreg_normalize_population_snapshot(island,false);
[objectives,names,directions] = isymreg_objective_matrix(island);
violation = reshape([island.records.constraint_violation],[],1);
pareto_options = struct( ...
    'feasibility_tolerance',options.feasibility_tolerance);
[rank,crowding] = isymreg_constrained_pareto_sort( ...
    objectives,violation,pareto_options);
for record_index = 1:numel(island.records)
    island.records(record_index).objectives = objectives(record_index,:);
    island.records(record_index).pareto_rank = rank(record_index);
    island.records(record_index).crowding_distance = crowding(record_index);
end
island.objective_names = names;
island.objective_directions = directions;
island.objectives_normalized = true;
island = isymreg_normalize_population_snapshot(island,false);

end

function value = numeric_field(record,names,default_value)

value = default_value;
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(record,name) && isnumeric(record.(name)) && ...
            isscalar(record.(name)) && isreal(record.(name))
        value = double(record.(name));
        return;
    end
end

end

function hash = normalize_hash(hash)

if isstring(hash) && isscalar(hash)
    hash = char(hash);
end
if ~ischar(hash) || size(hash,1) ~= 1 || isempty(hash)
    error('ISYMREG:InvalidCandidateHash','Every migration candidate requires a nonempty text hash.');
end

end

function [lineage,details] = standard_lineage(lineage,details)

if ~isstruct(details) || ~isscalar(details)
    details = struct;
end
template = empty_lineage;
names = fieldnames(template);
if ~isstruct(lineage) || ~isscalar(lineage)
    lineage = template;
    return;
end
original_lineage = lineage;
lineage = template;
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(original_lineage,name)
        lineage.(name) = original_lineage.(name);
    end
end
extra_names = setdiff(fieldnames(original_lineage),names,'stable');
if ~isempty(extra_names)
    base_names = intersect(fieldnames(original_lineage),names,'stable');
    metadata = original_lineage;
    if ~isempty(base_names)
        metadata = rmfield(metadata,base_names);
    end
    details.previous_lineage_metadata = metadata;
end

end

function details = migration_details(details,source,destination,generation)

if ~isstruct(details) || ~isscalar(details)
    details = struct;
end
event = struct('source_island',source,'destination_island',destination, ...
    'generation',generation);
has_compatible_history = false;
if isfield(details,'migration_history') && isstruct(details.migration_history)
    has_compatible_history = isequal( ...
        sort(fieldnames(details.migration_history)),sort(fieldnames(event)));
end
if has_compatible_history
    details.migration_history(end+1) = event;
else
    if isfield(details,'migration_history')
        details.previous_migration_history = details.migration_history;
    end
    details.migration_history = event;
end

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end
