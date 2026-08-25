function isr = isymreg_monitor_population_diversity(isr)

settings = isr.evolution.diversity_recovery;
if ~settings.enable
    return;
end
population_size = numel(isr.pop);
[unique_count,~] = ...
    isymreg_population_structural_diversity(isr,isr.pop);
best_fitness = global_training_best(isr);
completed_generations = isr.results.search_evaluations.generations;
statistics = struct('generation',isr.state.count-1, ...
    'best_fitness',best_fitness,'population_size',population_size, ...
    'unique_count',unique_count, ...
    'allow_trigger',completed_generations < isr.runcontrol.num_gen);
settings.minimisation = isr.fitness.minimisation;
if isfield(isr.state,'diversity_recovery')
    state = isr.state.diversity_recovery;
else
    state = struct;
end
[state,diagnostics] = isymreg_update_diversity_recovery( ...
    state,statistics,settings);
isr.state.diversity_recovery = state;
if ~isfield(isr.results,'diversity_recovery') || ...
        ~isstruct(isr.results.diversity_recovery)
    isr.results.diversity_recovery = struct( ...
        'history',diagnostics,'latest',diagnostics, ...
        'applications',empty_application());
else
    isr.results.diversity_recovery.history(end+1,1) = diagnostics;
    isr.results.diversity_recovery.latest = diagnostics;
end

end

function value = global_training_best(isr)

value = NaN;
if isfield(isr.results,'best') && isstruct(isr.results.best) && ...
        isfield(isr.results.best,'fitness') && ...
        isnumeric(isr.results.best.fitness) && ...
        isscalar(isr.results.best.fitness) && ...
        isreal(isr.results.best.fitness)
    value = double(isr.results.best.fitness);
end
if ~isfinite(value)
    finite_values = isr.fitness.values(isfinite(isr.fitness.values));
    if isempty(finite_values)
        if isr.fitness.minimisation
            value = Inf;
        else
            value = -Inf;
        end
    elseif isr.fitness.minimisation
        value = min(finite_values);
    else
        value = max(finite_values);
    end
end

end

function application = empty_application

application = repmat(struct('generation',0,'requested',0,'applied',0, ...
    'indices',zeros(0,1),'unique_applied',0,'feature_seeded_applied',0, ...
    'duplicate_retries',0, ...
    'operator_reset_fraction',0,'complexity_floor',Inf, ...
    'complexity_until_generation',NaN),0,1);

end
