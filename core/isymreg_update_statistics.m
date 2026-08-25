function isr = isymreg_update_statistics(isr)

nan_indices = isnan(isr.fitness.values);
if isr.fitness.minimisation
    isr.fitness.values(nan_indices) = Inf;
else
    infinite_indices = isinf(isr.fitness.values);
    isr.fitness.values(infinite_indices) = -Inf;
    isr.fitness.values(nan_indices) = -Inf;
end

population_indices = (1:numel(isr.fitness.values))';
best_train_index = best_population_index(isr,population_indices);
best_train = population_result(isr,best_train_index,false);
isr.state.best.fitness = best_train.fitness;
isr.state.best.individual = best_train.individual;
isr.state.best.returnvalues = best_train.returnvalues;
isr.state.best.complexity = best_train.complexity;
isr.state.best.nodecount = best_train.nodecount;
isr.state.best.index = best_train_index;
isr.state.best.constraint_violation = best_train.constraint_violation;

isr.results.history.bestfitness(isr.state.count,1) = best_train.fitness;
finite_indices = isfinite(isr.fitness.values);
isr.state.meanfitness = mean(isr.fitness.values(finite_indices));
isr.state.std_devfitness = std(isr.fitness.values(finite_indices));
isr.results.history.meanfitness(isr.state.count,1) = isr.state.meanfitness;
isr.results.history.std_devfitness(isr.state.count,1) = isr.state.std_devfitness;

[feasible_indices,violations] = feasible_population_indices(isr);
if isempty(feasible_indices)
    feasible_train = empty_feasible_result;
else
    feasible_index = best_population_index(isr,feasible_indices);
    feasible_train = population_result(isr,feasible_index,true);
    feasible_train.constraint_violation = violations(feasible_index);
end
isr.state.feasible_best = feasible_train;

if isr.state.count == 1
    isr.results.best = store_training_result(isr.results.best,best_train,isr,0);
    isr.results.feasible_best = store_initial_feasible_result( ...
        feasible_train,isr,isr.state.count-1);
else
    if better_result(best_train,isr.results.best,isr.fitness)
        isr.results.best = store_training_result( ...
            isr.results.best,best_train,isr,isr.state.count-1);
    end
    if feasible_train.available && ...
            (~isfield(isr.results,'feasible_best') || ...
            ~isfield(isr.results.feasible_best,'available') || ...
            ~isr.results.feasible_best.available || ...
            better_result(feasible_train,isr.results.feasible_best,isr.fitness))
        isr.results.feasible_best = store_training_result( ...
            feasible_train,feasible_train,isr,isr.state.count-1);
        isr.results.feasible_best.available = true;
        isr.results.feasible_best.about = ...
            'Best feasible individual on training data';
    end
end

end

function index = best_population_index(isr,candidate_indices)

candidate_indices = reshape(candidate_indices,[],1);
candidate_fitness = isr.fitness.values(candidate_indices);
if isr.fitness.minimisation
    best_fitness = min(candidate_fitness);
else
    best_fitness = max(candidate_fitness);
end
tied_indices = candidate_indices(candidate_fitness == best_fitness);
if numel(isr.fitness.complexity) == numel(isr.fitness.values)
    complexity = isr.fitness.complexity(tied_indices);
else
    complexity = zeros(numel(tied_indices),1);
    for tied_index = 1:numel(tied_indices)
        complexity(tied_index) = ...
            isymreg_tree_complexity(isr.pop{tied_indices(tied_index)});
    end
end
complexity = reshape(double(complexity),[],1);
complexity(~isfinite(complexity)) = Inf;
[~,relative_index] = min(complexity);
index = tied_indices(relative_index);

end

function result = population_result(isr,index,available)

result = struct;
result.available = logical(available);
result.fitness = isr.fitness.values(index);
result.individual = isr.pop{index};
result.returnvalues = isr.fitness.returnvalues{index};
result.complexity = isymreg_tree_complexity(result.individual);
result.nodecount = isymreg_tree_node_count(result.individual);
result.index = index;
result.constraint_violation = population_violation(isr,index);

end

function [indices,violations] = feasible_population_indices(isr)

population_size = numel(isr.fitness.values);
if ~isfield(isr.fitness,'constraint_violation')
    violations = zeros(population_size,1);
else
    value = isr.fitness.constraint_violation;
    if ~isnumeric(value) || ~isreal(value) || numel(value) ~= population_size
        violations = Inf(population_size,1);
    else
        violations = reshape(double(value),[],1);
        violations(~isfinite(violations) | violations < 0) = Inf;
    end
end
indices = find(violations <= feasibility_tolerance(isr));

end

function value = population_violation(isr,index)

if ~isfield(isr.fitness,'constraint_violation')
    value = 0;
    return;
end
violations = isr.fitness.constraint_violation;
if ~isnumeric(violations) || ~isreal(violations) || ...
        numel(violations) ~= numel(isr.fitness.values)
    value = Inf;
    return;
end
value = double(violations(index));
if ~isfinite(value) || value < 0
    value = Inf;
end

end

function value = feasibility_tolerance(isr)

value = 1e-12;
if isfield(isr,'selection') && isfield(isr.selection,'environmental') && ...
        isfield(isr.selection.environmental,'feasibility_tolerance')
    candidate = isr.selection.environmental.feasibility_tolerance;
    if isnumeric(candidate) && isscalar(candidate) && isreal(candidate) && ...
            isfinite(candidate) && candidate >= 0
        value = double(candidate);
    end
end

end

function result = empty_feasible_result

result = struct('about','Best feasible individual on training data', ...
    'available',false,'fitness',[],'individual',[], ...
    'returnvalues',[],'complexity',[],'nodecount',[],'index',[], ...
    'constraint_violation',Inf,'foundatgen',[],'eval_individual',[]);

end

function result = store_initial_feasible_result(candidate,isr,generation)

if ~candidate.available
    result = empty_feasible_result;
    return;
end
result = store_training_result(candidate,candidate,isr,generation);
result.available = true;
result.about = 'Best feasible individual on training data';

end

function destination = store_training_result(destination,candidate,isr,generation)

destination.fitness = candidate.fitness;
destination.individual = candidate.individual;
destination.returnvalues = candidate.returnvalues;
destination.complexity = candidate.complexity;
destination.nodecount = candidate.nodecount;
destination.constraint_violation = candidate.constraint_violation;
destination.foundatgen = generation;
destination.eval_individual = ...
    isymreg_tree_to_eval_string(candidate.individual,isr);

end

function value = better_result(candidate,current,fitness_settings)

if ~isfield(current,'fitness') || isempty(current.fitness)
    value = true;
    return;
end
if fitness_settings.complexityMeasure
    candidate_complexity = candidate.complexity;
    current_complexity = current.complexity;
else
    candidate_complexity = candidate.nodecount;
    current_complexity = current.nodecount;
end
if fitness_settings.minimisation
    value = candidate.fitness < current.fitness || ...
        (candidate.fitness == current.fitness && ...
        candidate_complexity < current_complexity);
else
    value = candidate.fitness > current.fitness || ...
        (candidate.fitness == current.fitness && ...
        candidate_complexity < current_complexity);
end

end
