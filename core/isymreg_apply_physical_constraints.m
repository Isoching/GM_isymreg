function isr = isymreg_apply_physical_constraints(isr)

settings = isr.fitness.physical;
if ~settings.enable
    return;
end
population_size = numel(isr.pop);
violations = zeros(population_size,1);
physical_violations = zeros(population_size,1);
bound_violations = zeros(population_size,1);
diagnostics = cell(population_size,1);
for population_index = 1:population_size
    try
        coefficients = isr.fitness.returnvalues{population_index};
        if isempty(coefficients) || any(~isfinite(coefficients(:)))
            error('ISYMREG:InvalidPhysicalCandidate', ...
                'Physical constraints require finite fitted coefficients.');
        end
        options = physical_options(settings);
        [physical_violation,physical_diagnostics] = ...
            isymreg_evaluate_physical_constraints( ...
            isr,isr.pop{population_index},coefficients,options);
        [bound_violation,bound_diagnostics] = evaluate_output_bounds( ...
            isr,isr.pop{population_index},coefficients,settings.output_bounds);
        [combined_violation,combined_weights] = combine_violations( ...
            physical_diagnostics,bound_violation,settings);
        base_violation = external_base_violation(isr,population_index);
        violations(population_index) = base_violation+combined_violation;
        physical_violations(population_index) = physical_violation;
        bound_violations(population_index) = bound_violation;
        diagnostics{population_index} = struct( ...
            'violation',violations(population_index), ...
            'external_base_violation',base_violation, ...
            'physical',physical_diagnostics,'output_bounds',bound_diagnostics, ...
            'combination_weights',combined_weights,'failed',false, ...
            'message','');
    catch exception
        if settings.strict
            rethrow(exception)
        end
        violations(population_index) = Inf;
        physical_violations(population_index) = Inf;
        bound_violations(population_index) = Inf;
        diagnostics{population_index} = struct( ...
            'violation',Inf,'external_base_violation',0, ...
            'physical',struct,'output_bounds',struct, ...
            'combination_weights',struct,'failed',true, ...
            'message',exception.message,'error_identifier',exception.identifier);
    end
end
isr.fitness.constraint_violation = violations;
isr.fitness.physical_violation = physical_violations;
isr.fitness.output_bound_violation = bound_violations;
isr.fitness.physical_diagnostics = diagnostics;
summary = struct('generation',isr.state.count-1, ...
    'feasible_count',sum(violations <= ...
    isr.selection.environmental.feasibility_tolerance), ...
    'finite_count',sum(isfinite(violations)), ...
    'mean_violation',finite_mean(violations), ...
    'maximum_violation',finite_maximum(violations));
if ~isfield(isr.results,'physical_constraints') || ...
        ~isstruct(isr.results.physical_constraints)
    isr.results.physical_constraints = struct('history',summary,'latest',summary);
else
    isr.results.physical_constraints.history(end+1,1) = summary;
    isr.results.physical_constraints.latest = summary;
end
isr.state.physical_constraints = summary;

end

function options = physical_options(settings)

options = struct('strict',settings.strict,'weights',struct( ...
    'dimensions',settings.weights.dimensions, ...
    'monotonicity',settings.weights.monotonicity, ...
    'conservation',settings.weights.conservation));
names = {'dimensions','monotonicity','conservation'};
for name_index = 1:numel(names)
    name = names{name_index};
    if settings.(name).enable && settings.weights.(name) > 0
        options.(name) = settings.(name);
    end
end

end

function [violation,diagnostics] = evaluate_output_bounds( ...
        isr,individual,coefficients,settings)

diagnostics = struct('enabled',settings.enable,'violation',0, ...
    'per_output',[],'scale',[],'maximum_excess',[],'sample_count',0);
if ~settings.enable
    violation = 0;
    return;
end
inputs = isr.userdata.xtrain;
response = isr.userdata.ytrain;
[design_matrix,~] = isymreg_evaluate_genes( ...
    isr,individual,inputs,struct('partition','train'));
prediction = design_matrix*coefficients;
output_count = size(prediction,2);
bounds = normalize_bounds(isr.fitness.constraints.output_bounds,output_count);
scale = resolve_output_scale(settings.scale,response,output_count);
lower = bounds(:,1)';
upper = bounds(:,2)';
excess = max(lower-prediction,0)+max(prediction-upper,0);
per_output = sqrt(mean((excess./scale).^2,1));
violation = sqrt(mean(per_output.^2));
diagnostics.violation = violation;
diagnostics.per_output = per_output;
diagnostics.scale = scale;
diagnostics.maximum_excess = max(excess,[],1);
diagnostics.sample_count = size(inputs,1);

end

function bounds = normalize_bounds(bounds,output_count)

if isvector(bounds) && numel(bounds) == 2
    bounds = repmat(reshape(bounds,1,2),output_count,1);
elseif ~isequal(size(bounds),[output_count 2])
    error('ISYMREG:InvalidOutputBounds', ...
        'Output bounds must contain one lower and upper limit per output.');
end
if any(isnan(bounds(:))) || any(bounds(:,1) > bounds(:,2))
    error('ISYMREG:InvalidOutputBounds','Every output bound must be ordered.');
end

end

function scale = resolve_output_scale(configured,response,output_count)

if isempty(configured)
    if isvector(response) && output_count == 1
        response = response(:);
    end
    if size(response,2) ~= output_count
        error('ISYMREG:ResponseOutputMismatch', ...
            'Training response columns must match model outputs.');
    end
    scale = std(response,0,1);
    fallback = max(abs(response),[],1);
    invalid = ~isfinite(scale) | scale <= eps;
    scale(invalid) = fallback(invalid);
    scale(~isfinite(scale) | scale <= eps) = 1;
elseif isscalar(configured)
    scale = repmat(double(configured),1,output_count);
elseif isnumeric(configured) && isvector(configured) && ...
        numel(configured) == output_count
    scale = reshape(double(configured),1,[]);
else
    error('ISYMREG:InvalidOutputScale', ...
        'Output-bound scale must contain one value per output.');
end

end

function [violation,weights] = combine_violations(diagnostics,bounds,settings)

component_names = {'dimensions','monotonicity','conservation'};
component_enabled = [settings.dimensions.enable ...
    settings.monotonicity.enable settings.conservation.enable];
component_weights = [settings.weights.dimensions ...
    settings.weights.monotonicity settings.weights.conservation];
component_values = zeros(1,numel(component_names));
for component_index = 1:numel(component_names)
    component_values(component_index) = ...
        diagnostics.component_violations.(component_names{component_index});
end
values = [component_values bounds];
weight_values = [component_weights settings.weights.output_bounds];
enabled = [component_enabled settings.output_bounds.enable];
active = enabled & weight_values > 0;
if any(~isfinite(values(active)))
    violation = Inf;
elseif any(active)
    violation = sum(values(active).*weight_values(active))/sum(weight_values(active));
else
    violation = 0;
end
weights = struct('dimensions',weight_values(1), ...
    'monotonicity',weight_values(2),'conservation',weight_values(3), ...
    'output_bounds',weight_values(4),'enabled',enabled,'active',active);

end

function value = external_base_violation(isr,index)

value = 0;
if isfield(isr.fitness,'external_constraint_violation') && ...
        numel(isr.fitness.external_constraint_violation) == numel(isr.pop)
    candidate = isr.fitness.external_constraint_violation(index);
    if isnumeric(candidate) && isscalar(candidate) && isreal(candidate) && ...
            candidate >= 0
        value = candidate;
    end
end

end

function value = finite_mean(values)

values = values(isfinite(values));
if isempty(values)
    value = Inf;
else
    value = mean(values);
end

end

function value = finite_maximum(values)

values = values(isfinite(values));
if isempty(values)
    value = Inf;
else
    value = max(values);
end

end
