function snapshot = isymreg_capture_population(isr)

if ~isstruct(isr) || ~isscalar(isr) || ~isfield(isr,'pop') || isempty(isr.pop)
    error('ISYMREG:EmptyPopulation','A nonempty ISYMREG population is required.');
end
population_size = numel(isr.pop);
if ~isfield(isr,'fitness') || ~isstruct(isr.fitness) || ...
        ~isfield(isr.fitness,'values') || numel(isr.fitness.values) ~= population_size
    error('ISYMREG:FitnessSizeMismatch','Fitness values must contain one entry per population member.');
end

[objectives,objective_names,objective_directions] = isymreg_objective_matrix(isr);
fitness_values = reshape(isr.fitness.values,[],1);
if ~isnumeric(fitness_values) || ~isreal(fitness_values)
    error('ISYMREG:FitnessSizeMismatch','Fitness values must be real numeric values.');
end
complexity = population_complexity(isr,population_size);
node_count = population_node_count(isr,population_size);
coefficients = population_coefficients(isr,population_size);
violations = population_violations(isr,population_size);
pareto_rank = population_scalar_field(isr.fitness,'pareto_rank',population_size,Inf);
crowding_distance = population_scalar_field( ...
    isr.fitness,'crowding_distance',population_size,0);
hashes = population_hashes(isr,coefficients,population_size);
lineage = population_lineage(isr,population_size);
[details,aligned_schema] = capture_aligned_fields(isr.fitness,population_size);
details = merge_population_details(isr,details,population_size);

record_template = struct('individual',[],'hash','','fitness',Inf,'objectives',[], ...
    'complexity',Inf,'node_count',Inf,'constraint_violation',0, ...
    'pareto_rank',Inf,'crowding_distance',0,'coefficients',[], ...
    'details',struct,'lineage',empty_lineage,'original_index',0);
records = repmat(record_template,population_size,1);
for population_index = 1:population_size
    records(population_index).individual = isr.pop{population_index};
    records(population_index).hash = hashes{population_index};
    records(population_index).fitness = fitness_values(population_index);
    records(population_index).objectives = objectives(population_index,:);
    records(population_index).complexity = complexity(population_index);
    records(population_index).node_count = node_count(population_index);
    records(population_index).constraint_violation = violations(population_index);
    records(population_index).pareto_rank = pareto_rank(population_index);
    records(population_index).crowding_distance = crowding_distance(population_index);
    records(population_index).coefficients = coefficients{population_index};
    records(population_index).details = details{population_index};
    records(population_index).lineage = lineage{population_index};
    records(population_index).original_index = population_index;
end

snapshot.records = records;
snapshot.source = 'isymreg_capture_population';
snapshot.population_size = population_size;
snapshot.generation = state_value(isr,'count',1)-1;
snapshot.run = state_value(isr,'run',1);
snapshot.fitness_minimisation = fitness_minimisation(isr);
snapshot.objective_names = objective_names;
snapshot.objective_directions = objective_directions;
snapshot.objectives_normalized = true;
snapshot.aligned_schema = aligned_schema;
snapshot = isymreg_normalize_population_snapshot(snapshot,false);

end

function details = merge_population_details(isr,details,population_size)

if ~isfield(isr,'state') || ~isstruct(isr.state) || ...
        ~isfield(isr.state,'population_details') || ...
        numel(isr.state.population_details) ~= population_size
    return;
end
stored = isr.state.population_details;
if isstruct(stored)
    stored = arrayfun(@(value) value,reshape(stored,[],1), ...
        'UniformOutput',false);
elseif iscell(stored)
    stored = reshape(stored,[],1);
else
    return;
end
for population_index = 1:population_size
    if ~isstruct(stored{population_index}) || ...
            ~isscalar(stored{population_index})
        continue;
    end
    fitness_fields = details{population_index}.fitness_fields;
    details{population_index} = stored{population_index};
    details{population_index}.fitness_fields = fitness_fields;
end

end

function values = population_complexity(isr,population_size)

if isfield(isr.fitness,'complexity') && numel(isr.fitness.complexity) == population_size
    values = reshape(double(isr.fitness.complexity),[],1);
    return;
end
values = zeros(population_size,1);
for population_index = 1:population_size
    values(population_index) = isymreg_tree_complexity(isr.pop{population_index});
end

end

function values = population_node_count(isr,population_size)

names = {'nodecount','node_count'};
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(isr.fitness,name) && numel(isr.fitness.(name)) == population_size
        values = reshape(double(isr.fitness.(name)),[],1);
        return;
    end
end
values = zeros(population_size,1);
for population_index = 1:population_size
    values(population_index) = isymreg_tree_node_count(isr.pop{population_index});
end

end

function coefficients = population_coefficients(isr,population_size)

coefficients = cell(population_size,1);
if ~isfield(isr.fitness,'returnvalues') || isempty(isr.fitness.returnvalues)
    return;
end
if numel(isr.fitness.returnvalues) ~= population_size
    error('ISYMREG:ReturnValueSizeMismatch','Fitness return values must contain one entry per population member.');
end
if iscell(isr.fitness.returnvalues)
    coefficients = reshape(isr.fitness.returnvalues,[],1);
else
    coefficients = reshape(num2cell(isr.fitness.returnvalues),[],1);
end

end

function values = population_violations(isr,population_size)

values = zeros(population_size,1);
names = {'constraint_violation','violations','violation'};
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(isr.fitness,name) && ~isempty(isr.fitness.(name))
        candidate = isr.fitness.(name);
        if ~isnumeric(candidate) || numel(candidate) ~= population_size || ~isreal(candidate)
            error('ISYMREG:ViolationSizeMismatch','Constraint violation must contain one real value per population member.');
        end
        values = reshape(double(candidate),[],1);
        return;
    end
end

end

function values = population_scalar_field(fitness,name,population_size,default_value)

values = repmat(default_value,population_size,1);
if ~isfield(fitness,name) || isempty(fitness.(name))
    return;
end
candidate = fitness.(name);
if ~isnumeric(candidate) || ~isreal(candidate) || numel(candidate) ~= population_size
    error('ISYMREG:PopulationFieldSizeMismatch', ...
        'Fitness field %s must contain one real value per population member.',name);
end
values = reshape(double(candidate),[],1);

end

function hashes = population_hashes(isr,coefficients,population_size)

hashes = aligned_hash_field(isr,population_size);
if ~isempty(hashes)
    return;
end
hashes = cell(population_size,1);
registry = isymreg_build_function_registry(isr);
for population_index = 1:population_size
    hashes{population_index} = isymreg_model_signature( ...
        isr.pop{population_index},coefficients{population_index},isr,registry);
end

end

function hashes = aligned_hash_field(isr,population_size)

hashes = {};
fitness_names = {'hashes','model_hashes','population_hashes'};
for name_index = 1:numel(fitness_names)
    name = fitness_names{name_index};
    if isfield(isr.fitness,name) && numel(isr.fitness.(name)) == population_size
        hashes = normalize_hashes(isr.fitness.(name),population_size);
        return;
    end
end
if isfield(isr,'state') && isstruct(isr.state) && ...
        isfield(isr.state,'population_hashes') && ...
        numel(isr.state.population_hashes) == population_size
    hashes = normalize_hashes(isr.state.population_hashes,population_size);
end

end

function hashes = normalize_hashes(values,population_size)

if isstring(values)
    values = cellstr(values(:));
elseif ischar(values) && size(values,1) == population_size
    values = cellstr(values);
elseif ~iscell(values)
    error('ISYMREG:InvalidPopulationHashes','Population hashes must be text values.');
end
hashes = reshape(values,[],1);
for index = 1:population_size
    if isstring(hashes{index}) && isscalar(hashes{index})
        hashes{index} = char(hashes{index});
    end
    if ~ischar(hashes{index}) || size(hashes{index},1) ~= 1 || isempty(hashes{index})
        error('ISYMREG:InvalidPopulationHashes','Every population member requires a nonempty text hash.');
    end
end

end

function lineage = population_lineage(isr,population_size)

lineage = repmat({empty_lineage()},population_size,1);
sources = {};
if isfield(isr.fitness,'lineage')
    sources{end+1} = isr.fitness.lineage;
end
if isfield(isr,'state') && isstruct(isr.state)
    if isfield(isr.state,'population_lineage')
        sources{end+1} = isr.state.population_lineage;
    elseif isfield(isr.state,'lineage')
        sources{end+1} = isr.state.lineage;
    end
end
for source_index = 1:numel(sources)
    values = sources{source_index};
    if numel(values) ~= population_size
        continue;
    end
    if iscell(values)
        lineage = reshape(values,[],1);
    elseif isstruct(values)
        lineage = arrayfun(@(value) value,reshape(values,[],1),'UniformOutput',false);
    end
    break;
end
for index = 1:population_size
    if ~isstruct(lineage{index}) || ~isscalar(lineage{index})
        lineage{index} = empty_lineage;
    end
end

end

function [details,schema] = capture_aligned_fields(fitness,population_size)

details = repmat({struct('fitness_fields',struct)},population_size,1);
schema_template = struct('owner','','name','','kind','', ...
    'original_size',[],'value_class','');
excluded = {'values','returnvalues','complexity','nodecount','objectives', ...
    'constraint_violation','violations','violation','hashes','model_hashes', ...
    'population_hashes','lineage','pareto_rank','crowding_distance','cache', ...
    'about','minimisation','complexityMeasure','label','fitfun','terminate', ...
    'terminate_value','regression','constraints','node_count', ...
    'objective_names','objective_directions','objectives_normalized'};
names = fieldnames(fitness);
schema = repmat(schema_template,numel(names),1);
schema_count = 0;
for name_index = 1:numel(names)
    name = names{name_index};
    if ismember(name,excluded)
        continue;
    end
    [aligned,kind,slices] = aligned_slices(fitness.(name),population_size);
    if ~aligned
        continue;
    end
    schema_count = schema_count+1;
    schema(schema_count) = struct('owner','fitness','name',name,'kind',kind, ...
        'original_size',size(fitness.(name)),'value_class',class(fitness.(name)));
    for population_index = 1:population_size
        details{population_index}.fitness_fields.(name) = slices{population_index};
    end
end
schema = schema(1:schema_count);

end

function [aligned,kind,slices] = aligned_slices(values,population_size)

aligned = false;
kind = '';
slices = cell(population_size,1);
if isnumeric(values) || islogical(values)
    if isvector(values) && numel(values) == population_size
        aligned = true;
        if isrow(values)
            kind = 'numeric_vector_row';
        else
            kind = 'numeric_vector_column';
        end
        for index = 1:population_size
            slices{index} = values(index);
        end
    elseif size(values,1) == population_size
        aligned = true;
        kind = 'numeric_rows';
        for index = 1:population_size
            subscripts = repmat({':'},1,ndims(values));
            subscripts{1} = index;
            slices{index} = values(subscripts{:});
        end
    end
elseif iscell(values)
    if isvector(values) && numel(values) == population_size
        aligned = true;
        kind = 'cell_vector';
        for index = 1:population_size
            slices{index} = values{index};
        end
    elseif size(values,1) == population_size
        aligned = true;
        kind = 'cell_rows';
        for index = 1:population_size
            slices{index} = values(index,:);
        end
    end
elseif isstruct(values) && numel(values) == population_size
    aligned = true;
    kind = 'struct_vector';
    for index = 1:population_size
        slices{index} = values(index);
    end
elseif ischar(values) && size(values,1) == population_size
    aligned = true;
    kind = 'char_rows';
    for index = 1:population_size
        slices{index} = values(index,:);
    end
end

end

function value = state_value(isr,name,default_value)

value = default_value;
if isfield(isr,'state') && isstruct(isr.state) && isfield(isr.state,name) && ...
        isnumeric(isr.state.(name)) && isscalar(isr.state.(name)) && ...
        isfinite(isr.state.(name))
    value = double(isr.state.(name));
end

end

function value = fitness_minimisation(isr)

value = true;
if isfield(isr.fitness,'minimisation') && isscalar(isr.fitness.minimisation)
    value = logical(isr.fitness.minimisation);
end

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end
