function snapshot = isymreg_normalize_population_snapshot(snapshot,allow_empty)

if nargin < 2
    allow_empty = false;
end
if ~isstruct(snapshot) || isempty(snapshot)
    error('ISYMREG:InvalidPopulationSnapshot','A population snapshot or candidate record array is required.');
end
if isscalar(snapshot) && isfield(snapshot,'records')
    records = snapshot.records;
else
    records = snapshot;
    snapshot = struct('records',records);
end
if ~isstruct(records) || (~allow_empty && isempty(records))
    error('ISYMREG:InvalidPopulationSnapshot','snapshot.records must be a candidate record array.');
end

records = reshape(records,[],1);
records = add_record_defaults(records);
objective_count = [];
for record_index = 1:numel(records)
    records(record_index) = normalize_record(records(record_index),record_index);
    if ~isempty(records(record_index).objectives)
        if isempty(objective_count)
            objective_count = numel(records(record_index).objectives);
        elseif numel(records(record_index).objectives) ~= objective_count
            error('ISYMREG:ObjectiveCountMismatch','Every candidate record must contain the same number of objectives.');
        end
    end
end

snapshot.records = records;
snapshot.population_size = numel(records);
snapshot.count = numel(records);
snapshot = synchronize_compatibility_fields(snapshot,objective_count);
if ~isfield(snapshot,'source') || isempty(snapshot.source)
    snapshot.source = 'isymreg_population_snapshot';
end
if ~isfield(snapshot,'aligned_schema')
    snapshot.aligned_schema = empty_schema;
end
if ~isfield(snapshot,'objective_names')
    snapshot.objective_names = {};
end
if ~isfield(snapshot,'objective_directions')
    snapshot.objective_directions = [];
end
if ~isfield(snapshot,'objectives_normalized')
    snapshot.objectives_normalized = true;
end

end

function records = add_record_defaults(records)

lineage = empty_lineage;
defaults = struct('individual',[],'hash','','fitness',Inf,'objectives',[], ...
    'complexity',Inf,'node_count',Inf,'constraint_violation',0, ...
    'pareto_rank',Inf,'crowding_distance',0,'coefficients',[], ...
    'details',struct,'lineage',lineage,'original_index',0);
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(records,name)
        [records.(name)] = deal(defaults.(name));
    end
end
records = orderfields(records);

end

function record = normalize_record(record,record_index)

if isempty(record.individual)
    error('ISYMREG:InvalidPopulationRecord','Candidate %d has no individual.',record_index);
end
if isstring(record.hash) && isscalar(record.hash)
    record.hash = char(record.hash);
end
if ~ischar(record.hash) || size(record.hash,1) ~= 1 || isempty(record.hash)
    error('ISYMREG:InvalidPopulationRecord','Candidate %d requires a nonempty text hash.',record_index);
end
validate_scalar(record.fitness,'fitness',record_index,true);
validate_scalar(record.complexity,'complexity',record_index,true);
validate_scalar(record.node_count,'node_count',record_index,true);
validate_scalar(record.constraint_violation,'constraint_violation',record_index,true);
validate_scalar(record.pareto_rank,'pareto_rank',record_index,true);
validate_scalar(record.crowding_distance,'crowding_distance',record_index,true);
if ~isempty(record.objectives)
    if ~isnumeric(record.objectives) || ~isvector(record.objectives) || ...
            ~isreal(record.objectives)
        error('ISYMREG:InvalidPopulationRecord','Candidate %d objectives must be a real numeric vector.',record_index);
    end
    record.objectives = reshape(double(record.objectives),1,[]);
end
if ~isstruct(record.details) || ~isscalar(record.details)
    error('ISYMREG:InvalidPopulationRecord','Candidate %d details must be a scalar structure.',record_index);
end
if ~isstruct(record.lineage) || ~isscalar(record.lineage)
    record.lineage = empty_lineage;
end
if ~isnumeric(record.original_index) || ~isscalar(record.original_index) || ...
        ~isreal(record.original_index) || ~isfinite(record.original_index) || ...
        record.original_index < 0 || mod(record.original_index,1) ~= 0
    record.original_index = record_index;
end
if record.original_index == 0
    record.original_index = record_index;
end

end

function validate_scalar(value,name,record_index,allow_nonfinite)

valid = isnumeric(value) && isscalar(value) && isreal(value);
if ~allow_nonfinite
    valid = valid && isfinite(value);
end
if ~valid
    error('ISYMREG:InvalidPopulationRecord', ...
        'Candidate %d field %s must be a real numeric scalar.',record_index,name);
end

end

function snapshot = synchronize_compatibility_fields(snapshot,objective_count)

records = snapshot.records;
count = numel(records);
snapshot.pop = cell(count,1);
snapshot.returnvalues = cell(count,1);
snapshot.hashes = cell(count,1);
snapshot.lineage = cell(count,1);
snapshot.fitness = zeros(count,1);
snapshot.complexity = zeros(count,1);
snapshot.node_count = zeros(count,1);
snapshot.violation = zeros(count,1);
snapshot.pareto_rank = zeros(count,1);
snapshot.crowding_distance = zeros(count,1);
if isempty(objective_count)
    snapshot.objectives = zeros(count,0);
else
    snapshot.objectives = zeros(count,objective_count);
end

for record_index = 1:count
    record = records(record_index);
    snapshot.pop{record_index} = record.individual;
    snapshot.returnvalues{record_index} = record.coefficients;
    snapshot.hashes{record_index} = record.hash;
    snapshot.lineage{record_index,1} = normalize_lineage(record.lineage);
    snapshot.fitness(record_index,1) = record.fitness;
    snapshot.complexity(record_index,1) = record.complexity;
    snapshot.node_count(record_index,1) = record.node_count;
    snapshot.violation(record_index,1) = record.constraint_violation;
    snapshot.pareto_rank(record_index,1) = record.pareto_rank;
    snapshot.crowding_distance(record_index,1) = record.crowding_distance;
    if ~isempty(record.objectives)
        snapshot.objectives(record_index,:) = record.objectives;
    end
end

end

function lineage = normalize_lineage(lineage)

template = empty_lineage;
names = fieldnames(template);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(lineage,name)
        lineage.(name) = template.(name);
    end
end
lineage = orderfields(lineage);

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end

function schema = empty_schema

schema = struct('owner',{},'name',{},'kind',{},'original_size',{},'value_class',{});

end
