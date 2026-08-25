function [objectives,names,directions] = isymreg_objective_matrix(source,options)

if nargin < 2 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidObjectiveOptions','Objective options must be a scalar structure.');
end

if isstruct(source) && isscalar(source) && isfield(source,'records')
    [raw_objectives,default_names,default_directions,already_normalized] = ...
        snapshot_objectives(source);
elseif isstruct(source) && isscalar(source) && isfield(source,'fitness') && ...
        isstruct(source.fitness)
    [raw_objectives,default_names,default_directions,already_normalized] = ...
        isr_objectives(source);
elseif isstruct(source) && ~isempty(source) && isfield(source,'objectives')
    temporary = struct('records',source);
    [raw_objectives,default_names,default_directions,already_normalized] = ...
        snapshot_objectives(temporary);
else
    error('ISYMREG:InvalidObjectiveSource', ...
        'The objective source must be an ISYMREG structure, population snapshot, or candidate records.');
end

objective_count = size(raw_objectives,2);
directions = resolve_directions(options,default_directions,objective_count);
names = resolve_names(options,default_names,objective_count);
if already_normalized && ~isfield(options,'directions')
    objectives = raw_objectives;
else
    objectives = raw_objectives.*reshape(directions,1,[]);
end

if ~isnumeric(objectives) || ~ismatrix(objectives) || isempty(objectives) || ...
        ~isreal(objectives)
    error('ISYMREG:InvalidObjectiveMatrix','The objective matrix must be a nonempty real numeric matrix.');
end
objectives = double(objectives);

end

function [objectives,names,directions,normalized] = snapshot_objectives(snapshot)

snapshot = isymreg_normalize_population_snapshot(snapshot,false);
records = snapshot.records;
has_objectives = ~cellfun(@isempty,{records.objectives});
if all(has_objectives)
    objective_count = numel(records(1).objectives);
    objectives = zeros(numel(records),objective_count);
    for record_index = 1:numel(records)
        objectives(record_index,:) = records(record_index).objectives;
    end
    names = field_or(snapshot,'objective_names',default_names(objective_count));
    directions = field_or(snapshot,'objective_directions',ones(1,objective_count));
    normalized = logical(field_or(snapshot,'objectives_normalized',true));
    return;
end
if any(has_objectives)
    error('ISYMREG:ObjectiveCountMismatch','Candidate objectives must be present for every record or none.');
end

fitness = reshape([records.fitness],[],1);
complexity = reshape([records.complexity],[],1);
minimisation = logical(field_or(snapshot,'fitness_minimisation',true));
objectives = [fitness complexity];
names = {'fitness','complexity'};
directions = [direction_value(minimisation) 1];
normalized = false;

end

function [objectives,names,directions,normalized] = isr_objectives(isr)

if ~isfield(isr,'pop') || isempty(isr.pop)
    error('ISYMREG:EmptyPopulation','The ISYMREG population is empty.');
end
population_size = numel(isr.pop);
if isfield(isr.fitness,'objectives') && ~isempty(isr.fitness.objectives)
    objectives = isr.fitness.objectives;
    if ~isnumeric(objectives) || size(objectives,1) ~= population_size
        error('ISYMREG:ObjectiveSizeMismatch','isr.fitness.objectives must have one row per population member.');
    end
    objective_count = size(objectives,2);
    names = field_or(isr.fitness,'objective_names',default_names(objective_count));
    directions = field_or(isr.fitness,'objective_directions',ones(1,objective_count));
    normalized = logical(field_or(isr.fitness,'objectives_normalized',false));
    return;
end

if ~isfield(isr.fitness,'values') || numel(isr.fitness.values) ~= population_size
    error('ISYMREG:FitnessSizeMismatch','isr.fitness.values must contain one value per population member.');
end
fitness = reshape(isr.fitness.values,[],1);
complexity = resolve_complexity(isr,population_size);
minimisation = true;
if isfield(isr.fitness,'minimisation')
    minimisation = logical(isr.fitness.minimisation);
end
objectives = [fitness complexity];
names = {'fitness','complexity'};
directions = [direction_value(minimisation) 1];
normalized = false;

end

function complexity = resolve_complexity(isr,population_size)

if isfield(isr.fitness,'complexity') && numel(isr.fitness.complexity) == population_size
    complexity = reshape(isr.fitness.complexity,[],1);
elseif isfield(isr.fitness,'nodecount') && numel(isr.fitness.nodecount) == population_size
    complexity = reshape(isr.fitness.nodecount,[],1);
else
    complexity = zeros(population_size,1);
    for population_index = 1:population_size
        complexity(population_index) = isymreg_tree_complexity(isr.pop{population_index});
    end
end

end

function directions = resolve_directions(options,defaults,objective_count)

if isfield(options,'directions') && ~isempty(options.directions)
    directions = options.directions;
else
    directions = defaults;
end
if ischar(directions) || isstring(directions) || iscell(directions)
    directions = parse_directions(directions);
end
if ~isnumeric(directions) || ~isvector(directions) || ...
        numel(directions) ~= objective_count || any(~ismember(directions,[-1 1]))
    error('ISYMREG:InvalidObjectiveDirections', ...
        'Objective directions must contain one +1 minimisation or -1 maximisation flag per objective.');
end
directions = reshape(double(directions),1,[]);

end

function directions = parse_directions(value)

if ischar(value)
    value = {value};
elseif isstring(value)
    value = cellstr(value(:));
end
directions = zeros(1,numel(value));
for index = 1:numel(value)
    token = lower(strtrim(char(value{index})));
    if ismember(token,{'min','minimise','minimize','minimisation','minimization'})
        directions(index) = 1;
    elseif ismember(token,{'max','maximise','maximize','maximisation','maximization'})
        directions(index) = -1;
    else
        error('ISYMREG:InvalidObjectiveDirections','Unknown objective direction: %s.',token);
    end
end

end

function names = resolve_names(options,defaults,objective_count)

if isfield(options,'names') && ~isempty(options.names)
    names = options.names;
else
    names = defaults;
end
if isstring(names)
    names = cellstr(names(:))';
elseif ischar(names)
    names = {names};
end
if ~iscell(names) || numel(names) ~= objective_count
    error('ISYMREG:InvalidObjectiveNames','One objective name is required per objective column.');
end
names = reshape(cellfun(@char,names,'UniformOutput',false),1,[]);

end

function names = default_names(count)

names = arrayfun(@(index) ['objective_' num2str(index)],1:count,'UniformOutput',false);

end

function value = direction_value(minimisation)

if minimisation
    value = 1;
else
    value = -1;
end

end

function value = field_or(structure,name,default_value)

if isfield(structure,name) && ~isempty(structure.(name))
    value = structure.(name);
else
    value = default_value;
end

end
