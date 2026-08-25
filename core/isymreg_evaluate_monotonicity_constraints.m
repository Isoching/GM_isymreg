function [violation,diagnostics] = isymreg_evaluate_monotonicity_constraints(isr,gene_expressions,coefficients,probe_x,options)

if nargin < 5 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidMonotonicityOptions', ...
        'Monotonicity options must be a scalar structure.');
end
validateattributes(probe_x,{'numeric'},{'2d','real','finite','nonempty'});
probe_x = double(probe_x);
expressions = normalize_expressions(gene_expressions,isr);
coefficients = normalize_coefficients(coefficients,numel(expressions));
constraints = normalize_constraints(options,size(probe_x,2),size(coefficients,2));
relative_step = numeric_option(options,'relative_step',1e-4,0,Inf,false);
absolute_step = numeric_option(options,'absolute_step',sqrt(eps),0,Inf,false);
bounds = resolve_bounds(options,probe_x);

record_template = struct('input_index',0,'output_index',0,'direction','', ...
    'sample_count',0,'violation_count',0,'violation_rate',0, ...
    'raw_violation',0,'normalization_scale',1,'violation',0, ...
    'minimum_signed_derivative',NaN,'median_signed_derivative',NaN, ...
    'maximum_signed_derivative',NaN,'step',NaN,'weight',1);
records = repmat(record_template,numel(constraints),1);
scores = zeros(numel(constraints),1);
weights = zeros(numel(constraints),1);

for constraint_index = 1:numel(constraints)
    constraint = constraints(constraint_index);
    input_index = constraint.input_index;
    output_index = constraint.output_index;
    input_span = bounds(input_index,2) - bounds(input_index,1);
    if input_span <= 0
        error('ISYMREG:DegenerateMonotonicityProbe', ...
            'Input %d has no nonzero probe-domain span.',input_index);
    end
    step = max(relative_step*input_span,absolute_step);
    lower_x = probe_x;
    upper_x = probe_x;
    lower_x(:,input_index) = max(bounds(input_index,1),probe_x(:,input_index)-step);
    upper_x(:,input_index) = min(bounds(input_index,2),probe_x(:,input_index)+step);
    denominator = upper_x(:,input_index)-lower_x(:,input_index);
    valid = denominator > max(eps(input_span),realmin);
    if ~any(valid)
        error('ISYMREG:DegenerateMonotonicityProbe', ...
            'Input %d does not admit finite differences inside the probe domain.',input_index);
    end
    lower_y = predict_outputs(isr,expressions,coefficients,lower_x(valid,:));
    upper_y = predict_outputs(isr,expressions,coefficients,upper_x(valid,:));
    derivative = (upper_y(:,output_index)-lower_y(:,output_index)) ./ denominator(valid);
    signed_derivative = constraint.direction_sign .* derivative;
    deficit = max(0,-signed_derivative-constraint.tolerance);
    raw_violation = mean(deficit);
    if isempty(constraint.scale)
        output_values = [lower_y(:,output_index);upper_y(:,output_index)];
        output_span = max(output_values)-min(output_values);
        normalization_scale = max([output_span/input_span median(abs(derivative)) sqrt(eps)]);
    else
        normalization_scale = constraint.scale;
    end
    score = raw_violation/normalization_scale;
    scores(constraint_index) = score;
    weights(constraint_index) = constraint.weight;
    records(constraint_index).input_index = input_index;
    records(constraint_index).output_index = output_index;
    records(constraint_index).direction = constraint.direction;
    records(constraint_index).sample_count = sum(valid);
    records(constraint_index).violation_count = sum(signed_derivative < -constraint.tolerance);
    records(constraint_index).violation_rate = records(constraint_index).violation_count/sum(valid);
    records(constraint_index).raw_violation = raw_violation;
    records(constraint_index).normalization_scale = normalization_scale;
    records(constraint_index).violation = score;
    records(constraint_index).minimum_signed_derivative = min(signed_derivative);
    records(constraint_index).median_signed_derivative = median(signed_derivative);
    records(constraint_index).maximum_signed_derivative = max(signed_derivative);
    records(constraint_index).step = step;
    records(constraint_index).weight = constraint.weight;
end

if isempty(scores)
    violation = 0;
else
    violation = sum(weights.*scores)/sum(weights);
end
diagnostics = struct;
diagnostics.enabled = ~isempty(constraints);
diagnostics.violation = violation;
diagnostics.constraint_count = numel(constraints);
diagnostics.constraints = records;
diagnostics.probe_sample_count = size(probe_x,1);
diagnostics.probe_bounds = bounds;
diagnostics.output_count = size(coefficients,2);

end

function constraints = normalize_constraints(options,input_count,output_count)

if ~isfield(options,'constraints') || isempty(options.constraints)
    constraints = repmat(struct('input_index',0,'output_index',0, ...
        'direction','','direction_sign',0,'tolerance',0,'scale',[], ...
        'weight',1),0,1);
    return
end
raw = options.constraints;
if ~isstruct(raw)
    error('ISYMREG:InvalidMonotonicityOptions','constraints must be a structure array.');
end
template = struct('input_index',0,'output_index',0,'direction','', ...
    'direction_sign',0,'tolerance',0,'scale',[],'weight',1);
constraints = repmat(template,numel(raw),1);
for index = 1:numel(raw)
    if ~isfield(raw(index),'input_index') || ~isfield(raw(index),'output_index') || ...
            ~isfield(raw(index),'direction')
        error('ISYMREG:InvalidMonotonicityOptions', ...
            'Every monotonicity constraint needs input_index, output_index, and direction.');
    end
    input_index = integer_index(raw(index).input_index,input_count,'input_index');
    output_index = integer_index(raw(index).output_index,output_count,'output_index');
    [direction,direction_sign] = normalize_direction(raw(index).direction);
    tolerance = field_numeric(raw(index),'tolerance',0,0,Inf,true);
    scale = [];
    if isfield(raw(index),'scale') && ~isempty(raw(index).scale)
        scale = field_numeric(raw(index),'scale',1,0,Inf,false);
    end
    weight = field_numeric(raw(index),'weight',1,0,Inf,false);
    constraints(index) = struct('input_index',input_index,'output_index',output_index, ...
        'direction',direction,'direction_sign',direction_sign, ...
        'tolerance',tolerance,'scale',scale,'weight',weight);
end
if sum([constraints.weight]) <= 0
    error('ISYMREG:InvalidMonotonicityOptions', ...
        'At least one monotonicity constraint must have positive weight.');
end

end

function [direction,sign_value] = normalize_direction(value)

if isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && any(value == [-1 1])
    sign_value = double(value);
    if sign_value > 0
        direction = 'increasing';
    else
        direction = 'decreasing';
    end
    return
end
if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) > 1
    error('ISYMREG:InvalidMonotonicityOptions','direction must be increasing, decreasing, 1, or -1.');
end
value = lower(strtrim(value));
if ismember(value,{'increasing','increase','nondecreasing','positive'})
    direction = 'increasing';
    sign_value = 1;
elseif ismember(value,{'decreasing','decrease','nonincreasing','negative'})
    direction = 'decreasing';
    sign_value = -1;
else
    error('ISYMREG:InvalidMonotonicityOptions','Unsupported monotonicity direction %s.',value);
end

end

function bounds = resolve_bounds(options,probe_x)

input_count = size(probe_x,2);
if isfield(options,'bounds') && ~isempty(options.bounds)
    bounds = options.bounds;
    if ~isnumeric(bounds) || ~isreal(bounds) || any(~isfinite(bounds(:))) || ...
            ~isequal(size(bounds),[input_count 2]) || any(bounds(:,2) < bounds(:,1))
        error('ISYMREG:InvalidMonotonicityOptions', ...
            'bounds must be an input-count-by-two finite matrix.');
    end
    tolerance = 10*eps(max(1,max(abs(bounds(:)))));
    if any(any(probe_x < bounds(:,1)'-tolerance)) || ...
            any(any(probe_x > bounds(:,2)'+tolerance))
        error('ISYMREG:InvalidMonotonicityOptions','Probe points must lie inside bounds.');
    end
    bounds = double(bounds);
else
    bounds = [min(probe_x,[],1)' max(probe_x,[],1)'];
end

end

function outputs = predict_outputs(isr,expressions,coefficients,input_data)

context = struct('use_cache',false,'expression_format','auto', ...
    'cache_namespace','physical_constraints');
design_matrix = isymreg_evaluate_genes(isr,expressions,input_data,context);
outputs = design_matrix*coefficients;
if ~isreal(outputs) || any(~isfinite(outputs(:)))
    error('ISYMREG:InvalidPhysicalPrediction', ...
        'Physical constraint probes produced non-finite or complex predictions.');
end

end

function expressions = normalize_expressions(value,isr)

if ischar(value)
    expressions = {value};
elseif isstring(value)
    expressions = cellstr(value(:))';
elseif iscell(value)
    expressions = reshape(value,1,[]);
else
    error('ISYMREG:InvalidGeneExpressions','Gene expressions must be supplied as text.');
end
expressions = isymreg_tree_to_eval_string(expressions,isr);
expressions = reshape(expressions,1,[]);

end

function coefficients = normalize_coefficients(value,gene_count)

if iscell(value)
    try
        value = cell2mat(cellfun(@(item) item(:),value(:)','UniformOutput',false));
    catch
        error('ISYMREG:InvalidModelCoefficients','Coefficient cells must have equal lengths.');
    end
end
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:)))
    error('ISYMREG:InvalidModelCoefficients','Coefficients must be finite real values.');
end
if isvector(value)
    value = value(:);
end
if size(value,1) ~= gene_count + 1 || isempty(value)
    error('ISYMREG:CoefficientCountMismatch', ...
        'Coefficients must contain one bias and one value per gene for each output.');
end
coefficients = double(value);

end

function value = integer_index(value,maximum,name)

if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value) || ...
        value < 1 || value > maximum || mod(value,1)
    error('ISYMREG:InvalidMonotonicityOptions','%s is outside the available model dimensions.',name);
end
value = double(value);

end

function value = numeric_option(options,name,default_value,minimum,maximum,allow_minimum)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
value = validate_scalar(value,name,minimum,maximum,allow_minimum);

end

function value = field_numeric(record,name,default_value,minimum,maximum,allow_minimum)

if isfield(record,name) && ~isempty(record.(name))
    value = record.(name);
else
    value = default_value;
end
value = validate_scalar(value,name,minimum,maximum,allow_minimum);

end

function value = validate_scalar(value,name,minimum,maximum,allow_minimum)

if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
    error('ISYMREG:InvalidMonotonicityOptions','%s is outside its valid range.',name);
end
valid_minimum = value > minimum;
if allow_minimum
    valid_minimum = value >= minimum;
end
if ~valid_minimum || value > maximum
    error('ISYMREG:InvalidMonotonicityOptions','%s is outside its valid range.',name);
end
value = double(value);

end
