function [optimized_individual,optimized_score,diagnostics] = isymreg_optimize_tree_constants(isr,individual,options)

if nargin < 3 || isempty(options)
    options = struct;
end

individual = normalize_individual(individual);
[locations,initial_constants] = locate_constants(individual);
options = complete_options(options,isr,numel(initial_constants));
initial_score = isymreg_score_regression_candidate(isr,individual,options.score_options);
optimized_individual = individual;
optimized_score = initial_score;
diagnostics = empty_diagnostics(initial_constants,initial_score);

if isempty(initial_constants) || ~initial_score.valid
    return;
end

selected_count = min(numel(initial_constants),options.max_constants);
selected_indices = 1:selected_count;
bounds = expand_bounds(options.bounds,numel(initial_constants));
lower = bounds(selected_indices,1);
upper = bounds(selected_indices,2);
initial_selected = min(max(initial_constants(selected_indices),lower),upper);
scale = search_scale(initial_selected,lower,upper);
initial_search_point = ones(size(initial_selected));
search_options = optimset('Display','off','MaxIter',options.max_iterations, ...
    'MaxFunEvals',options.max_function_evaluations,'TolX',options.tolerance, ...
    'TolFun',options.tolerance);
objective = @(search_point) evaluate_search_point(search_point,initial_selected,scale, ...
    lower,upper,initial_constants,selected_indices,individual,locations,isr,options);
[best_search_point,~,exit_flag,search_output] = ...
    fminsearch(objective,initial_search_point,search_options);
best_selected = bounded_values(best_search_point,initial_selected,scale,lower,upper);
best_constants = initial_constants;
best_constants(selected_indices) = best_selected;
candidate_individual = replace_constants(individual,locations,best_constants,options.precision);
candidate_score = isymreg_score_regression_candidate(isr,candidate_individual,options.score_options);

numerical_improvement = 8*eps(max(1,abs(initial_score.objective)));
required_improvement = max(options.minimum_improvement,numerical_improvement);
accepted = candidate_score.valid && ...
    initial_score.objective-candidate_score.objective >= required_improvement;
if accepted
    optimized_individual = candidate_individual;
    optimized_score = candidate_score;
    final_constants = best_constants;
else
    final_constants = initial_constants;
end

diagnostics.constant_count = numel(initial_constants);
diagnostics.optimized_indices = selected_indices;
diagnostics.initial_constants = initial_constants;
diagnostics.final_constants = final_constants;
diagnostics.initial_objective = initial_score.objective;
diagnostics.final_objective = optimized_score.objective;
diagnostics.improvement = initial_score.objective-optimized_score.objective;
diagnostics.required_improvement = required_improvement;
diagnostics.accepted = accepted;
diagnostics.exit_flag = exit_flag;
diagnostics.function_evaluations = search_output.funcCount;
diagnostics.iterations = search_output.iterations;
diagnostics.options = options;

end

function value = evaluate_search_point(search_point,initial_selected,scale,lower,upper, ...
        initial_constants,selected_indices,individual,locations,isr,options)

selected_values = bounded_values(search_point,initial_selected,scale,lower,upper);
constants = initial_constants;
constants(selected_indices) = selected_values;
candidate = replace_constants(individual,locations,constants,options.precision);
score = isymreg_score_regression_candidate(isr,candidate,options.score_options);
value = score.objective;
if ~score.valid || ~isfinite(value) || ~isreal(value)
    value = realmax('double')^(1/4);
end

end

function values = bounded_values(search_point,initial_values,scale,lower,upper)

values = initial_values+scale.*(reshape(search_point,[],1)-1);
values = min(max(values,lower),upper);

end

function scale = search_scale(initial_values,lower,upper)

scale = max(abs(initial_values),1);
finite_range = isfinite(lower) & isfinite(upper) & upper > lower;
scale(finite_range) = max(scale(finite_range),(upper(finite_range)-lower(finite_range))/4);

end

function [locations,values] = locate_constants(individual)

pattern = '\[\s*([+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[eE][+-]?\d+)?)\s*\]';
location_template = struct('gene_index',0,'start_index',0,'end_index',0);
starts_by_gene = cell(1,numel(individual));
ends_by_gene = cell(1,numel(individual));
tokens_by_gene = cell(1,numel(individual));
constant_count = 0;

for gene_index = 1:numel(individual)
    [starts_by_gene{gene_index},ends_by_gene{gene_index},tokens_by_gene{gene_index}] = ...
        regexp(individual{gene_index},pattern,'start','end','tokens');
    constant_count = constant_count+numel(starts_by_gene{gene_index});
end

locations = repmat(location_template,constant_count,1);
values = zeros(constant_count,1);
location_index = 0;

for gene_index = 1:numel(individual)
    starts = starts_by_gene{gene_index};
    ends = ends_by_gene{gene_index};
    tokens = tokens_by_gene{gene_index};
    for constant_index = 1:numel(starts)
        location_index = location_index+1;
        location = location_template;
        location.gene_index = gene_index;
        location.start_index = starts(constant_index);
        location.end_index = ends(constant_index);
        locations(location_index,1) = location;
        values(location_index,1) = str2double(tokens{constant_index}{1});
    end
end

end

function individual = replace_constants(individual,locations,values,precision)

for gene_index = 1:numel(individual)
    expression = individual{gene_index};
    location_indices = find([locations.gene_index] == gene_index);
    for position = numel(location_indices):-1:1
        location_index = location_indices(position);
        location = locations(location_index);
        replacement = ['[' sprintf('%.*g',precision,values(location_index)) ']'];
        expression = [expression(1:location.start_index-1) replacement ...
            expression(location.end_index+1:end)];
    end
    individual{gene_index} = expression;
end

end

function individual = normalize_individual(individual)

if ischar(individual)
    individual = {individual};
elseif isstring(individual)
    individual = cellstr(individual(:))';
elseif iscell(individual)
    individual = reshape(individual,1,[]);
else
    error('ISYMREG:InvalidIndividual','An individual must contain one or more text gene expressions.');
end

if isempty(individual)
    error('ISYMREG:InvalidIndividual','An individual must contain at least one gene.');
end

for gene_index = 1:numel(individual)
    if isstring(individual{gene_index}) && isscalar(individual{gene_index})
        individual{gene_index} = char(individual{gene_index});
    end
    if ~ischar(individual{gene_index}) || size(individual{gene_index},1) ~= 1
        error('ISYMREG:InvalidIndividual','Every gene must be a character vector or string scalar.');
    end
end

end

function options = complete_options(options,isr,constant_count)

defaults.max_iterations = 40;
defaults.max_function_evaluations = 400;
defaults.tolerance = 1e-7;
defaults.max_constants = Inf;
defaults.bounds = resolve_bounds(isr);
defaults.minimum_improvement = 0;
defaults.precision = 15;
defaults.score_options = struct;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.max_iterations,{'numeric'},{'scalar','integer','positive'});
validateattributes(options.max_function_evaluations,{'numeric'},{'scalar','integer','positive'});
validateattributes(options.tolerance,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(options.minimum_improvement,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.precision,{'numeric'},{'scalar','integer','>=',6,'<=',17});

if ~(isscalar(options.max_constants) && isreal(options.max_constants) && ...
        ((isfinite(options.max_constants) && options.max_constants >= 1 && ...
        mod(options.max_constants,1) == 0) || isinf(options.max_constants)))
    error('ISYMREG:InvalidConstantLimit','max_constants must be a positive integer or Inf.');
end
if constant_count > 0
    expand_bounds(options.bounds,constant_count);
end

end

function bounds = resolve_bounds(isr)

bounds = [-Inf Inf];
if isfield(isr,'nodes') && isfield(isr.nodes,'const') && ...
        isfield(isr.nodes.const,'range') && numel(isr.nodes.const.range) == 2
    bounds = reshape(isr.nodes.const.range,1,2);
end

end

function bounds = expand_bounds(bounds,constant_count)

validateattributes(bounds,{'numeric'},{'2d','real','nonempty'});
if isvector(bounds) && numel(bounds) == 2
    bounds = repmat(reshape(bounds,1,2),constant_count,1);
elseif ~isequal(size(bounds),[constant_count 2])
    error('ISYMREG:InvalidConstantBounds','Constant bounds must be a two-element vector or one row per constant.');
end
if any(isnan(bounds(:))) || any(bounds(:,1) > bounds(:,2))
    error('ISYMREG:InvalidConstantBounds','Every constant lower bound must not exceed its upper bound.');
end

end

function diagnostics = empty_diagnostics(initial_constants,initial_score)

diagnostics.constant_count = numel(initial_constants);
diagnostics.optimized_indices = [];
diagnostics.initial_constants = initial_constants;
diagnostics.final_constants = initial_constants;
diagnostics.initial_objective = initial_score.objective;
diagnostics.final_objective = initial_score.objective;
diagnostics.improvement = 0;
diagnostics.required_improvement = NaN;
diagnostics.accepted = false;
diagnostics.exit_flag = 0;
diagnostics.function_evaluations = 0;
diagnostics.iterations = 0;
diagnostics.options = struct;

end
