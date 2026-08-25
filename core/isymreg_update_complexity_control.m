function [control,diagnostics] = isymreg_update_complexity_control( ...
        control,statistics,options)

if nargin < 1 || isempty(control)
    control = struct;
end
if nargin < 2 || isempty(statistics)
    error('ISYMREG:MissingComplexityStatistics', ...
        'Population complexity statistics are required.');
end
if nargin < 3 || isempty(options)
    options = struct;
end
if ~isstruct(control) || ~isscalar(control) || ...
        ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidComplexityControl', ...
        'Complexity control state and options must be scalar structures.');
end

options = complete_options(options);
sample = normalize_statistics(statistics,options.minimisation);
control = complete_control(control,sample,options);
previous_limit = control.soft_limit;
previous_best = control.best_fitness;
[improvement_known,improved] = fitness_improved( ...
    sample.best_fitness,previous_best,options);

if improvement_known
    if improved
        control.best_fitness = sample.best_fitness;
        control.best_complexity = sample.best_complexity;
        control.stagnation_count = 0;
        control.last_improvement_generation = sample.generation;
    else
        control.stagnation_count = control.stagnation_count+1;
    end
end

raw_target = empirical_quantile(sample.complexity,options.target_quantile);
lower_bound = max(options.minimum_limit,control.best_complexity);
raw_target = min(options.maximum_limit,max(lower_bound,raw_target));
tightened = false;
if improvement_known && ~improved && control.stagnation_count > 0 && ...
        mod(control.stagnation_count,options.stagnation_window) == 0
    tightened = true;
    tightened_target = previous_limit*(1-options.tighten_fraction);
    raw_target = min(raw_target,max(lower_bound,tightened_target));
    control.tightening_count = control.tightening_count+1;
end

if ~options.enabled
    control.soft_limit = Inf;
    control.smoothed_target = Inf;
else
    if ~isfinite(control.smoothed_target)
        control.smoothed_target = raw_target;
    else
        control.smoothed_target = options.smoothing*control.smoothed_target+ ...
            (1-options.smoothing)*raw_target;
    end
    control.soft_limit = min(options.maximum_limit, ...
        max(lower_bound,control.smoothed_target));
end
control.enabled = options.enabled;
control.generation = sample.generation;
control.settings = options;
control.history.generation(end+1,1) = sample.generation;
control.history.soft_limit(end+1,1) = control.soft_limit;
control.history.raw_target(end+1,1) = raw_target;
control.history.best_fitness(end+1,1) = control.best_fitness;
control.history.stagnation_count(end+1,1) = control.stagnation_count;

diagnostics.previous_soft_limit = previous_limit;
diagnostics.soft_limit = control.soft_limit;
diagnostics.raw_target = raw_target;
diagnostics.smoothed_target = control.smoothed_target;
diagnostics.improvement_known = improvement_known;
diagnostics.improved = improved;
diagnostics.tightened = tightened;
diagnostics.stagnation_count = control.stagnation_count;
diagnostics.best_fitness = control.best_fitness;
diagnostics.best_complexity = control.best_complexity;
diagnostics.exceedance_fraction = mean(sample.complexity > control.soft_limit);
diagnostics.sample_size = numel(sample.complexity);

end

function options = complete_options(options)

defaults.enabled = true;
defaults.initial_limit = [];
defaults.minimum_limit = 1;
defaults.maximum_limit = Inf;
defaults.smoothing = 0.8;
defaults.target_quantile = 0.75;
defaults.stagnation_window = 10;
defaults.improvement_tolerance = 1e-6;
defaults.tighten_fraction = 0.1;
defaults.minimisation = true;
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.enabled,{'logical','numeric'},{'scalar'});
if ~isempty(options.initial_limit)
    validate_limit(options.initial_limit,'initial_limit');
end
validate_limit(options.minimum_limit,'minimum_limit');
validate_limit(options.maximum_limit,'maximum_limit');
if options.minimum_limit > options.maximum_limit
    error('ISYMREG:InvalidComplexityControl', ...
        'minimum_limit cannot exceed maximum_limit.');
end
validateattributes(options.smoothing,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<',1});
validateattributes(options.target_quantile,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
validateattributes(options.stagnation_window,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(options.improvement_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.tighten_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<',1});
validateattributes(options.minimisation,{'logical','numeric'},{'scalar'});
options.enabled = logical(options.enabled);
options.minimisation = logical(options.minimisation);

end

function validate_limit(value,name)

if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ...
        isnan(value) || value < 0
    error('ISYMREG:InvalidComplexityControl', ...
        '%s must be a nonnegative scalar or Inf.',name);
end

end

function sample = normalize_statistics(statistics,minimisation)

if isnumeric(statistics)
    complexity = statistics;
    statistics = struct;
elseif isstruct(statistics) && isscalar(statistics) && ...
        isfield(statistics,'complexity')
    complexity = statistics.complexity;
else
    error('ISYMREG:InvalidComplexityStatistics', ...
        'Statistics must be a complexity vector or a scalar structure containing complexity.');
end
if ~isnumeric(complexity) || ~isvector(complexity) || ~isreal(complexity)
    error('ISYMREG:InvalidComplexityStatistics', ...
        'Population complexity must be a real numeric vector.');
end
complexity = double(complexity(:));
complexity = complexity(isfinite(complexity) & complexity >= 0);
if isempty(complexity)
    error('ISYMREG:InvalidComplexityStatistics', ...
        'Population complexity must contain at least one finite nonnegative value.');
end

sample.complexity = complexity;
sample.generation = numeric_field(statistics,'generation',NaN);
if ~isfinite(sample.generation)
    sample.generation = 0;
end
validateattributes(sample.generation,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
sample.best_fitness = numeric_field(statistics,'best_fitness',NaN);
sample.best_complexity = numeric_field(statistics,'best_complexity',NaN);

if ~isfinite(sample.best_fitness) && isfield(statistics,'fitness') && ...
        isnumeric(statistics.fitness) && isvector(statistics.fitness) && ...
        numel(statistics.fitness) == numel(statistics.complexity)
    fitness = double(statistics.fitness(:));
    raw_complexity = double(statistics.complexity(:));
    valid = isfinite(fitness) & isfinite(raw_complexity) & raw_complexity >= 0;
    if any(valid)
        valid_indices = find(valid);
        if minimisation
            [sample.best_fitness,position] = min(fitness(valid));
        else
            [sample.best_fitness,position] = max(fitness(valid));
        end
        sample.best_complexity = raw_complexity(valid_indices(position));
    end
end
if ~isfinite(sample.best_complexity) || sample.best_complexity < 0
    sample.best_complexity = min(complexity);
end

end

function value = numeric_field(structure,name,default_value)

value = default_value;
if isfield(structure,name) && isnumeric(structure.(name)) && ...
        isscalar(structure.(name)) && isreal(structure.(name))
    value = double(structure.(name));
end

end

function control = complete_control(control,sample,options)

initial_target = empirical_quantile(sample.complexity,options.target_quantile);
if ~isempty(options.initial_limit)
    initial_target = options.initial_limit;
end
initial_target = min(options.maximum_limit,max(options.minimum_limit,initial_target));
defaults.enabled = options.enabled;
defaults.soft_limit = initial_target;
defaults.smoothed_target = initial_target;
if options.minimisation
    defaults.best_fitness = Inf;
else
    defaults.best_fitness = -Inf;
end
defaults.best_complexity = min(sample.complexity);
defaults.stagnation_count = 0;
defaults.tightening_count = 0;
defaults.generation = 0;
defaults.last_improvement_generation = NaN;
defaults.history = struct('generation',zeros(0,1),'soft_limit',zeros(0,1), ...
    'raw_target',zeros(0,1),'best_fitness',zeros(0,1), ...
    'stagnation_count',zeros(0,1));
defaults.settings = options;
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(control,name) || isempty(control.(name))
        control.(name) = defaults.(name);
    end
end

validate_limit(control.soft_limit,'control.soft_limit');
validate_limit(control.smoothed_target,'control.smoothed_target');
validateattributes(control.stagnation_count,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(control.tightening_count,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
history_fields = fieldnames(defaults.history);
if ~isstruct(control.history) || ~isscalar(control.history)
    control.history = defaults.history;
else
    for field_index = 1:numel(history_fields)
        name = history_fields{field_index};
        if ~isfield(control.history,name)
            control.history.(name) = defaults.history.(name);
        end
    end
end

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

function value = empirical_quantile(values,probability)

values = sort(double(values(:)));
if numel(values) == 1
    value = values;
    return;
end
position = 1+(numel(values)-1)*probability;
lower_index = floor(position);
upper_index = ceil(position);
weight = position-lower_index;
value = values(lower_index)*(1-weight)+values(upper_index)*weight;

end
