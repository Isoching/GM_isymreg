function isr = isymreg_restore_population(isr,snapshot)

if ~isstruct(isr) || ~isscalar(isr)
    error('ISYMREG:InvalidState','The destination ISYMREG value must be a scalar structure.');
end
snapshot = isymreg_normalize_population_snapshot(snapshot,false);
records = snapshot.records;
population_size = numel(records);

isr.pop = snapshot.pop;
if ~isfield(isr,'fitness') || ~isstruct(isr.fitness)
    isr.fitness = struct;
end
isr.fitness.values = snapshot.fitness;
isr.fitness.returnvalues = snapshot.returnvalues;
isr.fitness.complexity = snapshot.complexity;
isr.fitness.nodecount = snapshot.node_count;
isr.fitness.node_count = snapshot.node_count;
isr.fitness.objectives = snapshot.objectives;
isr.fitness.constraint_violation = snapshot.violation;
isr.fitness.violation = snapshot.violation;
isr.fitness.violations = snapshot.violation;
isr.fitness.hashes = snapshot.hashes;
isr.fitness.model_hashes = snapshot.hashes;
isr.fitness.population_hashes = snapshot.hashes;
isr.fitness.lineage = snapshot.lineage;
isr.fitness.pareto_rank = snapshot.pareto_rank;
isr.fitness.crowding_distance = snapshot.crowding_distance;
isr.fitness.objective_names = snapshot.objective_names;
isr.fitness.objective_directions = snapshot.objective_directions;
isr.fitness.objectives_normalized = true;
isr.fitness = restore_aligned_fields(isr.fitness,records,snapshot.aligned_schema);

if ~isfield(isr,'state') || ~isstruct(isr.state)
    isr.state = struct;
end
isr.state.population_lineage = snapshot.lineage;
isr.state.population_hashes = snapshot.hashes;
isr.state.population_details = reshape({records.details},[],1);
if ~isfield(isr.state,'current_individual') || isempty(isr.state.current_individual)
    isr.state.current_individual = population_size;
else
    current_individual = isr.state.current_individual;
    if ~isnumeric(current_individual) || ~isscalar(current_individual) || ...
            ~isreal(current_individual) || ~isfinite(current_individual)
        current_individual = population_size;
    end
    isr.state.current_individual = min(population_size,max(1,floor(current_individual)));
end
if ~isfield(isr,'runcontrol') || ~isstruct(isr.runcontrol)
    isr.runcontrol = struct;
end
isr.runcontrol.pop_size = population_size;

end

function fitness = restore_aligned_fields(fitness,records,schema)

for schema_index = 1:numel(schema)
    item = schema(schema_index);
    if ~strcmp(item.owner,'fitness') || ismember(item.name,canonical_fields())
        continue;
    end
    values = cell(numel(records),1);
    for record_index = 1:numel(records)
        details = records(record_index).details;
        if ~isfield(details,'fitness_fields') || ...
                ~isfield(details.fitness_fields,item.name)
            error('ISYMREG:PopulationSnapshotMismatch', ...
                'Candidate %d is missing aligned fitness field %s.',record_index,item.name);
        end
        values{record_index} = details.fitness_fields.(item.name);
    end
    fitness.(item.name) = assemble_values(values,item);
end

end

function value = assemble_values(values,schema)

switch schema.kind
    case 'numeric_vector_row'
        value = reshape(cat(1,values{:}),1,[]);
    case 'numeric_vector_column'
        value = reshape(cat(1,values{:}),[],1);
    case 'numeric_rows'
        value = cat(1,values{:});
    case 'cell_vector'
        if numel(schema.original_size) == 2 && schema.original_size(1) == 1
            value = reshape(values,1,[]);
        else
            value = reshape(values,[],1);
        end
    case 'cell_rows'
        value = cat(1,values{:});
    case 'struct_vector'
        value = [values{:}];
        if numel(schema.original_size) == 2 && schema.original_size(1) ~= 1
            value = reshape(value,[],1);
        end
    case 'char_rows'
        value = char(values);
    otherwise
        error('ISYMREG:UnknownAlignedFieldKind','Unknown aligned population field kind: %s.',schema.kind);
end

end

function names = canonical_fields

names = {'values','returnvalues','complexity','nodecount','objectives', ...
    'node_count','constraint_violation','violation','violations','hashes', ...
    'model_hashes','population_hashes','lineage','pareto_rank','crowding_distance', ...
    'objective_names','objective_directions','objectives_normalized'};

end
