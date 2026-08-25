function [islands,diagnostics] = isymreg_initialize_islands(snapshot,island_count,options)

if nargin < 3 || isempty(options)
    options = struct;
end

validateattributes(island_count,{'numeric'},{'scalar','integer','positive'});
[snapshot,records] = normalize_snapshot(snapshot);
population_size = numel(records);
if island_count > population_size
    error('ISYMREG:TooManyIslands','The island count cannot exceed the total population size.');
end

options = complete_options(options,snapshot);
if options.shuffle
    assignment_order = randperm(population_size);
else
    assignment_order = 1:population_size;
end

base_size = floor(population_size/island_count);
extra_count = mod(population_size,island_count);
island_sizes = base_size*ones(1,island_count);
island_sizes(1:extra_count) = island_sizes(1:extra_count)+1;
island_template = snapshot;
island_template.records = records([]);
island_template.island_index = 0;
island_template.population_size = 0;
island_template.generation = options.generation;
island_template.operator_state = options.operator_state;
island_template.annealing_state = options.annealing_state;
islands = repmat(island_template,1,island_count);

for island_index = 1:island_count
    count = island_sizes(island_index);
    selected = assignment_order(island_index:island_count:end);
    if numel(selected) ~= count
        error('ISYMREG:IslandAllocationFailed','Balanced island allocation produced an inconsistent size.');
    end
    assigned_records = reshape(records(selected),[],1);
    for record_index = 1:numel(assigned_records)
        [assigned_records(record_index).lineage, ...
            assigned_records(record_index).details] = initial_lineage( ...
            assigned_records(record_index).lineage, ...
            assigned_records(record_index).details, ...
            options.generation,island_index);
    end
    islands(island_index).records = assigned_records;
    islands(island_index).island_index = island_index;
    islands(island_index).population_size = count;
    islands(island_index).generation = options.generation;
    islands(island_index).operator_state = options.operator_state;
    islands(island_index).annealing_state = options.annealing_state;
    islands(island_index) = isymreg_normalize_population_snapshot( ...
        islands(island_index),false);
end

diagnostics.total_population_size = population_size;
diagnostics.island_count = island_count;
diagnostics.island_sizes = island_sizes;
diagnostics.assignment_order = assignment_order;
diagnostics.balanced = max(island_sizes)-min(island_sizes) <= 1;

end

function [snapshot,records] = normalize_snapshot(snapshot)

snapshot = isymreg_normalize_population_snapshot(snapshot,false);
records = snapshot.records;

end

function options = complete_options(options,snapshot)

if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidIslandOptions','Island options must be a scalar structure.');
end
defaults.shuffle = false;
defaults.generation = snapshot_generation(snapshot);
defaults.operator_state = struct;
defaults.annealing_state = struct;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.shuffle,{'logical','numeric'},{'scalar'});
validateattributes(options.generation,{'numeric'},{'scalar','integer','nonnegative'});
if ~isstruct(options.operator_state) || ~isscalar(options.operator_state) || ...
        ~isstruct(options.annealing_state) || ~isscalar(options.annealing_state)
    error('ISYMREG:InvalidIslandOptions','Operator and annealing states must be scalar structures.');
end
options.shuffle = logical(options.shuffle);

end

function generation = snapshot_generation(snapshot)

generation = 0;
if isfield(snapshot,'generation') && isnumeric(snapshot.generation) && ...
        isscalar(snapshot.generation) && isreal(snapshot.generation) && ...
        isfinite(snapshot.generation) && snapshot.generation >= 0 && ...
        mod(snapshot.generation,1) == 0
    generation = double(snapshot.generation);
end

end

function [lineage,details] = initial_lineage(lineage,details,generation,island)

template = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);
if ~isstruct(details) || ~isscalar(details)
    details = struct;
end
if ~isstruct(lineage) || ~isscalar(lineage)
    lineage = template;
end
names = fieldnames(template);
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
if isempty(lineage.operator)
    lineage.operator = 'initialization';
    lineage.mutation_type = 0;
    lineage.parent_hashes = {};
    lineage.generation = generation;
    lineage.island = island;
end

end
