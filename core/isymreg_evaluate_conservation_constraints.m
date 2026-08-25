function [violation,diagnostics] = isymreg_evaluate_conservation_constraints(isr,gene_expressions,coefficients,probe_x,options)

if nargin < 5 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidConservationOptions', ...
        'Conservation options must be a scalar structure.');
end
validateattributes(probe_x,{'numeric'},{'2d','real','finite','nonempty'});
probe_x = double(probe_x);
expressions = normalize_expressions(gene_expressions,isr);
coefficients = normalize_coefficients(coefficients,numel(expressions));
outputs = predict_outputs(isr,expressions,coefficients,probe_x);
linear_laws = normalize_linear_laws(options,size(outputs,2),size(outputs,1));
function_laws = normalize_function_laws(options);

linear_template = struct('name','','equation_count',0,'sample_count',0, ...
    'mean_absolute_residual',[],'maximum_absolute_residual',[], ...
    'scale',[],'equation_violations',[],'violation',0,'weight',1);
linear_records = repmat(linear_template,numel(linear_laws),1);
function_template = struct('name','','residual_count',0,'sample_count',0, ...
    'mean_absolute_residual',[],'maximum_absolute_residual',[], ...
    'scale',[],'residual_violations',[],'violation',0,'weight',1);
function_records = repmat(function_template,numel(function_laws),1);
scores = zeros(numel(linear_laws)+numel(function_laws),1);
weights = zeros(size(scores));
score_index = 0;

for law_index = 1:numel(linear_laws)
    law = linear_laws(law_index);
    left_side = outputs*law.A';
    residual = left_side-law.target;
    scale = resolve_scale(law.scale,residual,law.target);
    equation_scores = mean(abs(residual),1)./scale;
    law_score = sum(law.equation_weights.*equation_scores)/sum(law.equation_weights);
    score_index = score_index + 1;
    scores(score_index) = law_score;
    weights(score_index) = law.weight;
    linear_records(law_index).name = law.name;
    linear_records(law_index).equation_count = size(law.A,1);
    linear_records(law_index).sample_count = size(outputs,1);
    linear_records(law_index).mean_absolute_residual = mean(abs(residual),1);
    linear_records(law_index).maximum_absolute_residual = max(abs(residual),[],1);
    linear_records(law_index).scale = scale;
    linear_records(law_index).equation_violations = equation_scores;
    linear_records(law_index).violation = law_score;
    linear_records(law_index).weight = law.weight;
end

for law_index = 1:numel(function_laws)
    law = function_laws(law_index);
    residual = call_residual_function(law.residual_function,outputs,probe_x);
    residual = normalize_residual(residual,size(outputs,1),law.name);
    scale = resolve_scale(law.scale,residual,zeros(size(residual)));
    residual_scores = mean(abs(residual),1)./scale;
    law_score = mean(residual_scores);
    score_index = score_index + 1;
    scores(score_index) = law_score;
    weights(score_index) = law.weight;
    function_records(law_index).name = law.name;
    function_records(law_index).residual_count = size(residual,2);
    function_records(law_index).sample_count = size(residual,1);
    function_records(law_index).mean_absolute_residual = mean(abs(residual),1);
    function_records(law_index).maximum_absolute_residual = max(abs(residual),[],1);
    function_records(law_index).scale = scale;
    function_records(law_index).residual_violations = residual_scores;
    function_records(law_index).violation = law_score;
    function_records(law_index).weight = law.weight;
end

if isempty(scores)
    violation = 0;
else
    violation = sum(weights.*scores)/sum(weights);
end
diagnostics = struct;
diagnostics.enabled = ~isempty(scores);
diagnostics.violation = violation;
diagnostics.linear = linear_records;
diagnostics.functional = function_records;
diagnostics.linear_count = numel(linear_records);
diagnostics.functional_count = numel(function_records);
diagnostics.probe_sample_count = size(probe_x,1);
diagnostics.output_count = size(outputs,2);

end

function laws = normalize_linear_laws(options,output_count,sample_count)

template = struct('name','','A',[],'target',[],'scale',[], ...
    'weight',1,'equation_weights',[]);
if ~isfield(options,'linear') || isempty(options.linear)
    laws = repmat(template,0,1);
    return
end
raw = options.linear;
if ~isstruct(raw)
    error('ISYMREG:InvalidConservationOptions','linear must be a structure array.');
end
laws = repmat(template,numel(raw),1);
for index = 1:numel(raw)
    if ~isfield(raw(index),'A') || ~isfield(raw(index),'b')
        error('ISYMREG:InvalidConservationOptions','Every linear law needs A and b.');
    end
    A = raw(index).A;
    if ~isnumeric(A) || ~ismatrix(A) || ~isreal(A) || any(~isfinite(A(:))) || ...
            isempty(A) || size(A,2) ~= output_count
        error('ISYMREG:InvalidConservationOptions', ...
            'A must be a finite equation-by-output matrix.');
    end
    equation_count = size(A,1);
    target = normalize_target(raw(index).b,sample_count,equation_count);
    scale = [];
    if isfield(raw(index),'scale') && ~isempty(raw(index).scale)
        scale = normalize_positive_vector(raw(index).scale,equation_count,'scale');
    end
    weight = scalar_field(raw(index),'weight',1,true);
    equation_weights = ones(1,equation_count);
    if isfield(raw(index),'equation_weights') && ~isempty(raw(index).equation_weights)
        equation_weights = normalize_nonnegative_vector( ...
            raw(index).equation_weights,equation_count,'equation_weights');
        if sum(equation_weights) <= 0
            error('ISYMREG:InvalidConservationOptions', ...
                'At least one equation weight must be positive.');
        end
    end
    name = ['linear_' num2str(index)];
    if isfield(raw(index),'name') && ~isempty(raw(index).name)
        name = text_scalar(raw(index).name,'name');
    end
    laws(index) = struct('name',name,'A',double(A),'target',target, ...
        'scale',scale,'weight',weight,'equation_weights',equation_weights);
end

end

function laws = normalize_function_laws(options)

template = struct('name','','residual_function',[],'scale',[],'weight',1);
raw = {};
if isfield(options,'functions') && ~isempty(options.functions)
    if ~isstruct(options.functions)
        error('ISYMREG:InvalidConservationOptions','functions must be a structure array.');
    end
    for index = 1:numel(options.functions)
        raw{end+1,1} = options.functions(index);
    end
end
if isfield(options,'residual_function') && ~isempty(options.residual_function)
    direct = struct('residual_function',options.residual_function);
    if isfield(options,'scale')
        direct.scale = options.scale;
    end
    if isfield(options,'weight')
        direct.weight = options.weight;
    end
    if isfield(options,'name')
        direct.name = options.name;
    end
    raw{end+1,1} = direct;
end
laws = repmat(template,numel(raw),1);
for index = 1:numel(raw)
    record = raw{index};
    if isfield(record,'residual_function')
        residual_function = record.residual_function;
    elseif isfield(record,'residual')
        residual_function = record.residual;
    else
        error('ISYMREG:InvalidConservationOptions', ...
            'Every functional law needs a residual_function.');
    end
    if ~isa(residual_function,'function_handle')
        error('ISYMREG:InvalidConservationOptions','residual_function must be a function handle.');
    end
    scale = [];
    if isfield(record,'scale') && ~isempty(record.scale)
        scale = record.scale;
        if ~isnumeric(scale) || ~isreal(scale) || any(~isfinite(scale(:))) || any(scale(:) <= 0)
            error('ISYMREG:InvalidConservationOptions','Functional residual scale must be positive and finite.');
        end
        scale = double(scale(:)');
    end
    weight = scalar_field(record,'weight',1,true);
    name = ['function_' num2str(index)];
    if isfield(record,'name') && ~isempty(record.name)
        name = text_scalar(record.name,'name');
    end
    laws(index) = struct('name',name,'residual_function',residual_function, ...
        'scale',scale,'weight',weight);
end

end

function target = normalize_target(value,sample_count,equation_count)

if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || isempty(value)
    error('ISYMREG:InvalidConservationOptions','b must be finite and real.');
end
if isscalar(value)
    target = repmat(double(value),sample_count,equation_count);
elseif isvector(value) && numel(value) == equation_count
    target = repmat(reshape(double(value),1,[]),sample_count,1);
elseif isequal(size(value),[sample_count equation_count])
    target = double(value);
else
    error('ISYMREG:InvalidConservationOptions', ...
        'b must be scalar, one value per equation, or one row per probe sample.');
end

end

function residual = call_residual_function(residual_function,outputs,probe_x)

argument_count = nargin(residual_function);
if argument_count == 1
    residual = residual_function(outputs);
else
    residual = residual_function(outputs,probe_x);
end

end

function residual = normalize_residual(value,sample_count,name)

if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || isempty(value)
    error('ISYMREG:InvalidConservationResidual', ...
        'Residual function %s must return finite real numeric values.',name);
end
if isscalar(value)
    residual = double(value);
elseif isvector(value) && numel(value) == sample_count
    residual = double(value(:));
elseif size(value,1) == sample_count
    residual = double(value);
else
    error('ISYMREG:InvalidConservationResidual', ...
        'Residual function %s must return one row per probe sample.',name);
end

end

function scale = resolve_scale(configured,residual,target)

column_count = size(residual,2);
if isempty(configured)
    scale = max([ones(1,column_count);mean(abs(target),1)],[],1);
else
    scale = configured;
    if isscalar(scale)
        scale = repmat(scale,1,column_count);
    end
    if ~isnumeric(scale) || ~isreal(scale) || any(~isfinite(scale(:))) || ...
            any(scale(:) <= 0) || numel(scale) ~= column_count
        error('ISYMREG:InvalidConservationOptions', ...
            'Each residual column requires a positive finite scale.');
    end
    scale = reshape(double(scale),1,[]);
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

function value = normalize_positive_vector(value,count,name)

if isscalar(value)
    value = repmat(value,1,count);
end
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || ...
        any(value(:) <= 0) || numel(value) ~= count
    error('ISYMREG:InvalidConservationOptions','%s must contain positive finite values.',name);
end
value = reshape(double(value),1,[]);

end

function value = normalize_nonnegative_vector(value,count,name)

if isscalar(value)
    value = repmat(value,1,count);
end
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || ...
        any(value(:) < 0) || numel(value) ~= count
    error('ISYMREG:InvalidConservationOptions','%s must contain finite nonnegative values.',name);
end
value = reshape(double(value),1,[]);

end

function value = scalar_field(record,name,default_value,strictly_positive)

if isfield(record,name) && ~isempty(record.(name))
    value = record.(name);
else
    value = default_value;
end
if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
    error('ISYMREG:InvalidConservationOptions','%s must be a valid finite scalar.',name);
end
valid_lower = value >= 0;
if strictly_positive
    valid_lower = value > 0;
end
if ~valid_lower
    error('ISYMREG:InvalidConservationOptions','%s must be a valid finite scalar.',name);
end
value = double(value);

end

function value = text_scalar(value,name)

if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) > 1
    error('ISYMREG:InvalidConservationOptions','%s must be a text scalar.',name);
end
value = strtrim(value);

end
