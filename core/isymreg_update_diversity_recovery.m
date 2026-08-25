function [state,diagnostics] = isymreg_update_diversity_recovery( ...
        state,statistics,options)

if nargin < 1 || isempty(state)
    state = struct;
end
if nargin < 2 || ~isstruct(statistics) || ~isscalar(statistics)
    error('ISYMREG:InvalidDiversityStatistics', ...
        'Population diversity statistics must be a scalar structure.');
end
if nargin < 3 || isempty(options)
    options = struct;
end
options = complete_options(options);
statistics = normalize_statistics(statistics);
state = complete_state(state,options);

previous_best = state.best_fitness;
[improvement_known,improved] = fitness_improved( ...
    statistics.best_fitness,previous_best,options);
if improvement_known
    if improved
        state.best_fitness = statistics.best_fitness;
        state.stagnation_count = 0;
        state.last_improvement_generation = statistics.generation;
    else
        state.stagnation_count = state.stagnation_count+1;
    end
end

unique_fraction = statistics.unique_count/statistics.population_size;
low_diversity = unique_fraction <= options.minimum_unique_fraction;
stagnated = state.stagnation_count >= options.stagnation_window;
cooled_down = ~isfinite(state.last_event_generation) || ...
    statistics.generation-state.last_event_generation >= ...
    options.cooldown_generations;
event_available = state.event_count < options.maximum_events;
triggered = options.enable && state.pending_replacements == 0 && ...
    statistics.allow_trigger && stagnated && low_diversity && ...
    cooled_down && event_available;
replacement_count = 0;
if triggered
    replacement_count = max(options.minimum_replacements, ...
        ceil(options.replacement_fraction*statistics.population_size));
    replacement_count = min(statistics.population_size-1,replacement_count);
    state.pending_replacements = replacement_count;
    state.event_count = state.event_count+1;
    state.scheduled_replacements = ...
        state.scheduled_replacements+replacement_count;
    state.last_event_generation = statistics.generation;
    state.stagnation_count = 0;
end

state.enabled = options.enable;
state.generation = statistics.generation;
state.unique_count = statistics.unique_count;
state.unique_fraction = unique_fraction;
state.settings = options;
state.history.generation(end+1,1) = statistics.generation;
state.history.best_fitness(end+1,1) = state.best_fitness;
state.history.unique_count(end+1,1) = statistics.unique_count;
state.history.unique_fraction(end+1,1) = unique_fraction;
state.history.stagnation_count(end+1,1) = state.stagnation_count;
state.history.triggered(end+1,1) = triggered;
state.history.replacement_count(end+1,1) = replacement_count;

diagnostics = struct('generation',statistics.generation, ...
    'population_size',statistics.population_size, ...
    'unique_count',statistics.unique_count, ...
    'unique_fraction',unique_fraction,'previous_best_fitness',previous_best, ...
    'best_fitness',state.best_fitness,'improvement_known',improvement_known, ...
    'improved',improved,'stagnation_count',state.stagnation_count, ...
    'low_diversity',low_diversity,'stagnated',stagnated, ...
    'cooled_down',cooled_down,'event_available',event_available, ...
    'triggered',triggered,'allow_trigger',statistics.allow_trigger, ...
    'replacement_count',replacement_count,'event_count',state.event_count, ...
    'options',options);

end

function options = complete_options(options)

if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidDiversityRecoveryOptions', ...
        'Diversity recovery options must be a scalar structure.');
end
defaults = struct('enable',false,'stagnation_window',8, ...
    'improvement_tolerance',1e-6,'minimum_unique_fraction',0.25, ...
    'replacement_fraction',0.3,'minimum_replacements',1, ...
    'cooldown_generations',8,'maximum_events',3, ...
    'operator_reset_fraction',0.75,'complexity_margin',1, ...
    'complexity_relax_generations',4,'duplicate_attempts',50, ...
    'feature_seed_fraction',0.5,'minimisation',true);
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end
if ~(islogical(options.enable) || isnumeric(options.enable)) || ...
        ~isscalar(options.enable) || ~isreal(options.enable) || ...
        ~isfinite(double(options.enable))
    error('ISYMREG:InvalidDiversityRecoveryOptions', ...
        'enable must be a logical scalar.');
end
options.enable = logical(options.enable);
validateattributes(options.stagnation_window,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(options.improvement_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.minimum_unique_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<=',1});
validateattributes(options.replacement_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<',1});
validateattributes(options.minimum_replacements,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(options.cooldown_generations,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(options.operator_reset_fraction,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
validateattributes(options.complexity_margin,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.complexity_relax_generations,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(options.duplicate_attempts,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(options.feature_seed_fraction,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
if ~isnumeric(options.maximum_events) || ~isscalar(options.maximum_events) || ...
        ~isreal(options.maximum_events) || options.maximum_events < 0 || ...
        ~(isinf(options.maximum_events) || ...
        (isfinite(options.maximum_events) && mod(options.maximum_events,1) == 0))
    error('ISYMREG:InvalidDiversityRecoveryOptions', ...
        'maximum_events must be a nonnegative integer or Inf.');
end
if ~(islogical(options.minimisation) || isnumeric(options.minimisation)) || ...
        ~isscalar(options.minimisation) || ~isreal(options.minimisation) || ...
        ~isfinite(double(options.minimisation))
    error('ISYMREG:InvalidDiversityRecoveryOptions', ...
        'minimisation must be a logical scalar.');
end
options.minimisation = logical(options.minimisation);

end

function statistics = normalize_statistics(statistics)

required = {'generation','best_fitness','population_size','unique_count'};
if ~all(isfield(statistics,required))
    error('ISYMREG:InvalidDiversityStatistics', ...
        'Diversity statistics require generation, best_fitness, population_size, and unique_count.');
end
if ~isfield(statistics,'allow_trigger') || isempty(statistics.allow_trigger)
    statistics.allow_trigger = true;
end
if ~(islogical(statistics.allow_trigger) || ...
        isnumeric(statistics.allow_trigger)) || ...
        ~isscalar(statistics.allow_trigger) || ...
        ~isreal(statistics.allow_trigger) || ...
        ~isfinite(double(statistics.allow_trigger))
    error('ISYMREG:InvalidDiversityStatistics', ...
        'allow_trigger must be a logical scalar.');
end
validateattributes(statistics.generation,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
if ~isnumeric(statistics.best_fitness) || ...
        ~isscalar(statistics.best_fitness) || ...
        ~isreal(statistics.best_fitness) || isnan(statistics.best_fitness)
    error('ISYMREG:InvalidDiversityStatistics', ...
        'best_fitness must be a real scalar other than NaN.');
end
validateattributes(statistics.population_size,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(statistics.unique_count,{'numeric'}, ...
    {'scalar','real','finite','integer','positive', ...
    '<=',statistics.population_size});
statistics.generation = double(statistics.generation);
statistics.best_fitness = double(statistics.best_fitness);
statistics.population_size = double(statistics.population_size);
statistics.unique_count = double(statistics.unique_count);
statistics.allow_trigger = logical(statistics.allow_trigger);

end

function state = complete_state(state,options)

if ~isstruct(state) || ~isscalar(state)
    error('ISYMREG:InvalidDiversityRecoveryState', ...
        'Diversity recovery state must be a scalar structure.');
end
if options.minimisation
    initial_best = Inf;
else
    initial_best = -Inf;
end
defaults = struct('enabled',options.enable,'best_fitness',initial_best, ...
    'stagnation_count',0,'last_improvement_generation',NaN, ...
    'last_event_generation',-Inf,'event_count',0, ...
    'pending_replacements',0,'scheduled_replacements',0, ...
    'applied_replacements',0,'last_applied_generation',NaN, ...
    'generation',0,'unique_count',0,'unique_fraction',0, ...
    'history',empty_history(),'settings',options);
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(state,name) || isempty(state.(name))
        state.(name) = defaults.(name);
    end
end
validateattributes(state.stagnation_count,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(state.event_count,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(state.pending_replacements,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});

end

function history = empty_history

history = struct('generation',zeros(0,1),'best_fitness',zeros(0,1), ...
    'unique_count',zeros(0,1),'unique_fraction',zeros(0,1), ...
    'stagnation_count',zeros(0,1),'triggered',false(0,1), ...
    'replacement_count',zeros(0,1));

end

function [known,improved] = fitness_improved(current,previous,options)

known = isfinite(current);
improved = false;
if ~known
    return;
end
if ~isfinite(previous)
    improved = true;
    return;
end
tolerance = options.improvement_tolerance*max(1,abs(previous));
if options.minimisation
    improved = current < previous-tolerance;
else
    improved = current > previous+tolerance;
end

end
