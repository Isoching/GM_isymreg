function isr = isymreg_evaluate_population(isr)

isr = refresh_evaluator_dataset_hashes(isr);
if isr.runcontrol.parallel.enable && isr.runcontrol.parallel.ok
    isr = evaluate_parallel(isr);
else
    isr = evaluate_serial(isr);
end

function isr = evaluate_serial(isr)

population_size = isr.runcontrol.pop_size;
cache_hits = false(population_size,1);

for individual_index = 1:population_size
    [fitness,complexity,return_values,cache_hits(individual_index),isr] = ...
        evaluate_individual(isr,individual_index);
    isr.fitness.values(individual_index,1) = fitness;
    isr.fitness.complexity(individual_index,1) = complexity;
    isr.fitness.returnvalues{individual_index,1} = return_values;
end
isr = record_search_evaluations(isr,cache_hits);

function isr = evaluate_parallel(isr)

population_size = isr.runcontrol.pop_size;
fitness_values = zeros(population_size,1);
complexities = zeros(population_size,1);
return_values = cell(population_size,1);
cache_hits = false(population_size,1);

parfor individual_index = 1:population_size
    [fitness_values(individual_index),complexities(individual_index), ...
        return_values{individual_index},cache_hits(individual_index)] = ...
        evaluate_individual(isr,individual_index);
end

isr.fitness.values = fitness_values;
isr.fitness.complexity = complexities;
isr.fitness.returnvalues = return_values;
isr.state.current_individual = population_size;
isr = record_search_evaluations(isr,cache_hits);

function [fitness,complexity,return_values,cache_hit,isr] = ...
        evaluate_individual(isr,individual_index)

isr.state.current_individual = individual_index;
cache_hit = false;

if isr.runcontrol.usecache && isr.fitness.cache.isKey(individual_index)
    cached_result = isr.fitness.cache(individual_index);
    fitness = cached_result.value;
    complexity = cached_result.complexity;
    return_values = cached_result.returnvalues;
    cache_hit = true;
    return
end

individual = isr.pop{individual_index};
evaluation_strings = isymreg_tree_to_eval_string(individual,isr);

if isr.fitness.complexityMeasure
    complexity = isymreg_tree_complexity(individual);
else
    complexity = isymreg_tree_node_count(individual);
end

[fitness,isr] = feval(isr.fitness.fitfun,evaluation_strings,isr);
return_values = isr.fitness.returnvalues{individual_index};

function isr = record_search_evaluations(isr,cache_hits)

if ~isfield(isr,'results') || ~isstruct(isr.results)
    isr.results = struct;
end
if ~isfield(isr.results,'search_evaluations') || ...
        ~isstruct(isr.results.search_evaluations) || ...
        ~isscalar(isr.results.search_evaluations)
    isr.results.search_evaluations = empty_search_evaluations;
end
counter = isr.results.search_evaluations;
required_fields = fieldnames(empty_search_evaluations);
for field_index = 1:numel(required_fields)
    field_name = required_fields{field_index};
    if ~isfield(counter,field_name) || isempty(counter.(field_name))
        counter.(field_name) = 0;
    end
end
population_slots = numel(cache_hits);
fitness_cache_hits = sum(cache_hits);
counter.population_slots = counter.population_slots+population_slots;
counter.fitness_calls = counter.fitness_calls+population_slots-fitness_cache_hits;
counter.fitness_cache_hits = counter.fitness_cache_hits+fitness_cache_hits;
counter.generations = counter.generations+1;
isr.results.search_evaluations = counter;

function isr = refresh_evaluator_dataset_hashes(isr)

isr.state.evaluator_dataset_hashes_verified = false;
if ~isr.runcontrol.usecache || ~isymreg_is_regression_fitness(isr) || ...
        ~isfield(isr.runcontrol,'cache') || ...
        ~isstruct(isr.runcontrol.cache) || ...
        ~isfield(isr.runcontrol.cache,'gene_outputs') || ...
        ~isr.runcontrol.cache.gene_outputs
    return;
end
partitions = isymreg_dataset_partitions(isr,{'train','validation'});
hashes = struct;
for partition_index = 1:numel(partitions)
    if partitions(partition_index).available
        hashes.(partitions(partition_index).key) = ...
            isymreg_hash_numeric_data(partitions(partition_index).inputs);
    end
end
isr.runcontrol.cache.dataset_hashes = hashes;
isr.state.evaluator_dataset_hashes_verified = true;

function counter = empty_search_evaluations

counter = struct('population_slots',0,'fitness_calls',0, ...
    'fitness_cache_hits',0,'generations',0);
