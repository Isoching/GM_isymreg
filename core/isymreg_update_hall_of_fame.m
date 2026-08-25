function isr = isymreg_update_hall_of_fame(isr)

if ~isfield(isr,'results') || ~isfield(isr.results,'hall_of_fame')
    isr.results.hall_of_fame = isymreg_empty_hall_of_fame(isr);
end

hall_of_fame = isr.results.hall_of_fame;
if ~hall_of_fame.enabled
    return;
end
hall_of_fame.entries = normalize_entry_fields(hall_of_fame.entries);

entry_count = numel(hall_of_fame.entries);
signature_index = containers.Map('KeyType','char','ValueType','double');
for entry_index = 1:entry_count
    signature_index(entry_identity_key(hall_of_fame.entries(entry_index))) = entry_index;
end

population_size = numel(isr.pop);
registry = isymreg_build_function_registry(isr);
for population_index = 1:population_size
    hall_of_fame.total_seen = hall_of_fame.total_seen + 1;
    if population_index > numel(isr.fitness.values) || ...
            population_index > numel(isr.fitness.returnvalues)
        continue;
    end

    training_fitness = isr.fitness.values(population_index);
    coefficients = isr.fitness.returnvalues{population_index};
    if ~isscalar(training_fitness) || ~isreal(training_fitness) || ...
            ~isfinite(training_fitness) || ~valid_coefficients(coefficients)
        continue;
    end

    encoded_genes = isr.pop{population_index};
    try
        evaluation_strings = isymreg_tree_to_eval_string(encoded_genes,isr);
        [signature,canonical_identity] = ...
            isymreg_model_signature(encoded_genes,coefficients,isr,registry);
    catch
        continue;
    end

    hall_of_fame.valid_seen = hall_of_fame.valid_seen + 1;
    identity_key = [signature char(31) canonical_identity];
    if isKey(signature_index,identity_key)
        hall_of_fame.duplicate_count = hall_of_fame.duplicate_count + 1;
        continue;
    end

    entry = create_entry(isr,population_index,encoded_genes,evaluation_strings, ...
        coefficients,signature,canonical_identity,training_fitness);
    if isempty(hall_of_fame.entries)
        hall_of_fame.entries = entry;
    else
        entry = orderfields(entry,hall_of_fame.entries);
        hall_of_fame.entries(end+1,1) = entry;
    end
    hall_of_fame.unique_seen = hall_of_fame.unique_seen + 1;
    signature_index(identity_key) = numel(hall_of_fame.entries);
end

hall_of_fame.entries = refresh_entry_constraints(hall_of_fame.entries,isr);
if isfinite(hall_of_fame.max_entries) && ...
        numel(hall_of_fame.entries) > hall_of_fame.max_entries
    hall_of_fame.entries = truncate_entries( ...
        hall_of_fame.entries,hall_of_fame.max_entries, ...
        isr.fitness.minimisation,feasibility_tolerance(isr));
    hall_of_fame.truncated = true;
end

isr.results.hall_of_fame = hall_of_fame;

end

function entries = normalize_entry_fields(entries)

if isempty(entries)
    return;
end
if ~isfield(entries,'constraint_violation')
    [entries.constraint_violation] = deal(0);
end
if ~isfield(entries,'base_constraint_violation')
    values = num2cell(reshape([entries.constraint_violation],1,[]));
    [entries.base_constraint_violation] = values{:};
end
if ~isfield(entries,'complexity_constraint_violation')
    [entries.complexity_constraint_violation] = deal(0);
end
if ~isfield(entries,'complexity_constraint_limit')
    [entries.complexity_constraint_limit] = deal(Inf);
end

end

function value = valid_coefficients(coefficients)

if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end
value = isempty(coefficients) || ...
    (isnumeric(coefficients) && ismatrix(coefficients) && isreal(coefficients) && ...
    all(isfinite(coefficients(:))));

end

function entry = create_entry(isr,population_index,encoded_genes,evaluation_strings, ...
        coefficients,signature,canonical_identity,training_fitness)

if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end

model.encoded_genes = reshape(encoded_genes,1,[]);
model.evaluation_strings = reshape(evaluation_strings,1,[]);
model.coefficients = coefficients;
model.selector = 'hall_of_fame';
model.source = 'hall_of_fame';
model.population_index = [];
[model.output_count,model.output_names] = output_metadata(isr,coefficients);
model.output_name = model.output_names{1};
model.input_count = input_count(isr);
model.input_names = input_names(isr,model.input_count);
model.used_input_indices = isymreg_scan_gene_inputs(model.evaluation_strings,model.input_count);
model.used_input_indices = find(model.used_input_indices > 0);
model.used_input_names = model.input_names(model.used_input_indices);
model.output_metadata = struct('name',model.output_name, ...
    'names',{model.output_names},'count',model.output_count);
model.input_metadata = struct('count',model.input_count,'names',{model.input_names}, ...
    'used_indices',model.used_input_indices,'used_names',{model.used_input_names});

validation = empty_validation;
provenance = struct('run',isr.state.run,'generation',isr.state.count-1, ...
    'population_index',population_index);
complexity = isymreg_tree_complexity(encoded_genes);
base_violation = population_constraint_violation(isr,population_index);
[constraint_violation,complexity_violation,complexity_limit] = ...
    isymreg_hof_constraint_value(isr,base_violation,complexity);
entry = struct('signature',signature,'canonical_identity',canonical_identity, ...
    'model',model,'training_fitness',training_fitness, ...
    'complexity',complexity, ...
    'node_count',isymreg_tree_node_count(encoded_genes), ...
    'base_constraint_violation',base_violation, ...
    'complexity_constraint_violation',complexity_violation, ...
    'complexity_constraint_limit',complexity_limit, ...
    'constraint_violation',constraint_violation, ...
    'physical',population_physical_diagnostics(isr,population_index), ...
    'validation',validation,'provenance',provenance);

end

function validation = empty_validation

validation = struct('available',false,'rmse',Inf,'r2',NaN,'mse',Inf, ...
    'sse',Inf,'mae',Inf,'maxe',Inf,'r',NaN,'aggregate',struct, ...
    'per_output',struct,'output_count',0,'output_names',{{}}, ...
    'output_weights',[],'output_scale',[],'message','Not evaluated.');

end

function value = population_constraint_violation(isr,index)

value = 0;
if isfield(isr.fitness,'constraint_violation') && ...
        numel(isr.fitness.constraint_violation) == numel(isr.pop)
    candidate = isr.fitness.constraint_violation(index);
    if isnumeric(candidate) && isscalar(candidate) && isreal(candidate) && ...
            candidate >= 0
        value = double(candidate);
    end
end

end

function entries = refresh_entry_constraints(entries,isr)

for entry_index = 1:numel(entries)
    if isfield(entries,'base_constraint_violation')
        base_violation = entries(entry_index).base_constraint_violation;
    else
        base_violation = entries(entry_index).constraint_violation;
    end
    [entries(entry_index).constraint_violation, ...
        entries(entry_index).complexity_constraint_violation, ...
        entries(entry_index).complexity_constraint_limit] = ...
        isymreg_hof_constraint_value( ...
        isr,base_violation,entries(entry_index).complexity);
    entries(entry_index).base_constraint_violation = base_violation;
end

end

function value = population_physical_diagnostics(isr,index)

value = struct;
if isfield(isr.fitness,'physical_diagnostics') && ...
        numel(isr.fitness.physical_diagnostics) == numel(isr.pop)
    if iscell(isr.fitness.physical_diagnostics)
        candidate = isr.fitness.physical_diagnostics{index};
    else
        candidate = isr.fitness.physical_diagnostics(index);
    end
    if isstruct(candidate) && isscalar(candidate)
        value = candidate;
    end
end

end

function [count,names] = output_metadata(isr,coefficients)

count = max(1,size(coefficients,2));
try
    options = isymreg_regression_output_options(isr,count);
    names = options.output_names;
catch
    names = arrayfun(@(index) ['y' num2str(index)], ...
        1:count,'UniformOutput',false);
end

end

function value = input_count(isr)

value = 0;
if isfield(isr,'nodes') && isfield(isr.nodes,'inputs') && ...
        isfield(isr.nodes.inputs,'num_inp') && ~isempty(isr.nodes.inputs.num_inp)
    value = double(isr.nodes.inputs.num_inp);
elseif isfield(isr,'userdata') && isfield(isr.userdata,'xtrain')
    value = size(isr.userdata.xtrain,2);
end

end

function names = input_names(isr,count)

names = arrayfun(@(index) ['x' num2str(index)],1:count,'UniformOutput',false);
if ~isfield(isr,'nodes') || ~isfield(isr.nodes,'inputs') || ...
        ~isfield(isr.nodes.inputs,'names')
    return;
end
stored_names = isr.nodes.inputs.names;
if ischar(stored_names)
    stored_names = {stored_names};
elseif isstring(stored_names)
    stored_names = cellstr(stored_names);
end
for input_index = 1:min(count,numel(stored_names))
    if ~isempty(stored_names{input_index})
        names{input_index} = char(stored_names{input_index});
    end
end

end

function entries = truncate_entries(entries,max_entries,minimisation,tolerance)

fitness = [entries.training_fitness]';
if ~minimisation
    fitness = -fitness;
end
complexity = [entries.complexity]';
violation = [entries.constraint_violation]';
violation(~isfinite(violation)) = Inf;
infeasible = violation > tolerance;
primary = fitness;
secondary = complexity;
tertiary = violation;
primary(infeasible) = violation(infeasible);
secondary(infeasible) = fitness(infeasible);
tertiary(infeasible) = complexity(infeasible);
runs = reshape(arrayfun(@(entry) entry.provenance.run,entries),[],1);
generations = reshape(arrayfun(@(entry) entry.provenance.generation,entries),[],1);
population_indices = reshape( ...
    arrayfun(@(entry) entry.provenance.population_index,entries),[],1);
signatures = reshape({entries.signature},[],1);
[~,lexical_order] = sort(signatures);
lexical_rank = zeros(numel(entries),1);
lexical_rank(lexical_order) = 1:numel(entries);
[~,order] = sortrows([infeasible primary secondary tertiary runs generations ...
    population_indices lexical_rank],1:8);
entries = entries(order(1:max_entries));

end

function value = feasibility_tolerance(isr)

value = 1e-12;
if isfield(isr,'selection') && isfield(isr.selection,'environmental') && ...
        isfield(isr.selection.environmental,'feasibility_tolerance')
    value = isr.selection.environmental.feasibility_tolerance;
end

end

function key = entry_identity_key(entry)

canonical_identity = '';
if isfield(entry,'canonical_identity')
    canonical_identity = entry.canonical_identity;
end
key = [entry.signature char(31) canonical_identity];

end
