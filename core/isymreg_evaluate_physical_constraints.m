function [violation,diagnostics] = isymreg_evaluate_physical_constraints(isr,individual_or_model,coefficients,options)

if nargin < 3
    coefficients = [];
end
if nargin < 4 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidPhysicalConstraintOptions', ...
        'Physical constraint options must be a scalar structure.');
end
strict = logical_option(options,'strict',true);
[expressions,coefficients] = resolve_model(individual_or_model,coefficients);
enabled = resolve_enabled_components(options);
weights = resolve_weights(options);
component_names = {'dimensions','monotonicity','conservation'};
component_scores = zeros(1,3);
component_diagnostics = struct;
probe_sources = struct('monotonicity','unused','conservation','unused');

if enabled(1)
    dimension_options = options.dimensions;
    if ~isempty(coefficients)
        dimension_options.coefficients = coefficients;
    end
    [component_scores(1),component_diagnostics.dimensions] = evaluate_component( ...
        @() dimension_component(isr,expressions,dimension_options),strict,'dimensions');
else
    component_diagnostics.dimensions = disabled_component('dimensions');
end

if enabled(2)
    [component_scores(2),component_diagnostics.monotonicity] = evaluate_component( ...
        @() monotonicity_component(isr,expressions,coefficients,options),strict,'monotonicity');
    if isfield(component_diagnostics.monotonicity,'probe_source')
        probe_sources.monotonicity = component_diagnostics.monotonicity.probe_source;
    end
else
    component_diagnostics.monotonicity = disabled_component('monotonicity');
end

if enabled(3)
    [component_scores(3),component_diagnostics.conservation] = evaluate_component( ...
        @() conservation_component(isr,expressions,coefficients,options),strict,'conservation');
    if isfield(component_diagnostics.conservation,'probe_source')
        probe_sources.conservation = component_diagnostics.conservation.probe_source;
    end
else
    component_diagnostics.conservation = disabled_component('conservation');
end

active = enabled & weights > 0;
if any(enabled) && ~any(active)
    error('ISYMREG:InvalidPhysicalConstraintOptions', ...
        'At least one enabled physical constraint component must have positive weight.');
end
if any(active)
    active_scores = component_scores(active);
    active_weights = weights(active);
    if any(isinf(active_scores))
        violation = Inf;
    else
        violation = sum(active_weights.*active_scores)/sum(active_weights);
    end
else
    violation = 0;
end

diagnostics = struct;
diagnostics.violation = violation;
diagnostics.raw_violation = violation;
diagnostics.strict = strict;
diagnostics.enabled = struct('dimensions',enabled(1), ...
    'monotonicity',enabled(2),'conservation',enabled(3));
diagnostics.component_names = component_names;
diagnostics.component_violations = struct('dimensions',component_scores(1), ...
    'monotonicity',component_scores(2),'conservation',component_scores(3));
diagnostics.weights = struct('dimensions',weights(1), ...
    'monotonicity',weights(2),'conservation',weights(3));
diagnostics.components = component_diagnostics;
diagnostics.probe_sources = probe_sources;
diagnostics.data_access = struct('allowed_sources',{{'explicit_probe_x','xtrain'}}, ...
    'validation_accessed',false,'test_accessed',false);

end

function [score,diagnostics] = dimension_component(isr,expressions,options)

[gene_dimensions,score,diagnostics] = isymreg_analyze_dimensions(isr,expressions,options);
diagnostics.gene_dimensions = gene_dimensions;

end

function [score,diagnostics] = monotonicity_component(isr,expressions,coefficients,options)

[probe_x,source] = resolve_probe_x(isr,options,options.monotonicity,'monotonicity');
[score,diagnostics] = isymreg_evaluate_monotonicity_constraints( ...
    isr,expressions,coefficients,probe_x,options.monotonicity);
diagnostics.probe_source = source;

end

function [score,diagnostics] = conservation_component(isr,expressions,coefficients,options)

[probe_x,source] = resolve_probe_x(isr,options,options.conservation,'conservation');
[score,diagnostics] = isymreg_evaluate_conservation_constraints( ...
    isr,expressions,coefficients,probe_x,options.conservation);
diagnostics.probe_source = source;

end

function [score,diagnostics] = evaluate_component(callback,strict,name)

try
    [score,diagnostics] = callback();
catch exception
    if strict
        rethrow(exception)
    end
    score = Inf;
    diagnostics = struct('enabled',true,'violation',Inf,'failed',true, ...
        'component',name,'error_identifier',exception.identifier, ...
        'error_message',exception.message);
end
if ~isnumeric(score) || ~isscalar(score) || ~isreal(score) || isnan(score) || score < 0
    if strict
        error('ISYMREG:InvalidPhysicalConstraintViolation', ...
            'Component %s returned an invalid raw violation.',name);
    end
    score = Inf;
    diagnostics = struct('enabled',true,'violation',Inf,'failed',true, ...
        'component',name,'error_identifier','ISYMREG:InvalidPhysicalConstraintViolation', ...
        'error_message','The component returned an invalid raw violation.');
end

end

function [expressions,coefficients] = resolve_model(value,coefficients)

stored_coefficients = [];
if isstruct(value) && isscalar(value)
    if isfield(value,'evaluation_strings') && ~isempty(value.evaluation_strings)
        expressions = value.evaluation_strings;
    elseif isfield(value,'encoded_genes') && ~isempty(value.encoded_genes)
        expressions = value.encoded_genes;
    elseif isfield(value,'individual') && ~isempty(value.individual)
        expressions = value.individual;
    elseif isfield(value,'genes') && isstruct(value.genes) && isfield(value.genes,'geneStrs')
        expressions = value.genes.geneStrs;
    else
        error('ISYMREG:InvalidModel','The supplied model does not contain gene expressions.');
    end
    if isfield(value,'coefficients')
        stored_coefficients = value.coefficients;
    elseif isfield(value,'returnvalues')
        stored_coefficients = value.returnvalues;
    elseif isfield(value,'genes') && isstruct(value.genes) && isfield(value.genes,'geneWeights')
        stored_coefficients = value.genes.geneWeights;
    end
else
    expressions = value;
end
if isempty(coefficients)
    coefficients = stored_coefficients;
end
if ischar(expressions)
    expressions = {expressions};
elseif isstring(expressions)
    expressions = cellstr(expressions(:))';
elseif iscell(expressions)
    expressions = reshape(expressions,1,[]);
else
    error('ISYMREG:InvalidModel','Model genes must be supplied as text.');
end
for gene_index = 1:numel(expressions)
    if isstring(expressions{gene_index}) && isscalar(expressions{gene_index})
        expressions{gene_index} = char(expressions{gene_index});
    end
    if ~ischar(expressions{gene_index}) || size(expressions{gene_index},1) > 1
        error('ISYMREG:InvalidModel','Every model gene must be a text scalar.');
    end
end
if ~isempty(coefficients)
    coefficients = normalize_coefficients(coefficients,numel(expressions));
end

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

function enabled = resolve_enabled_components(options)

enabled = false(1,3);
names = {'dimensions','monotonicity','conservation'};
for index = 1:numel(names)
    name = names{index};
    if ~isfield(options,name) || isempty(options.(name))
        continue
    end
    component = options.(name);
    if ~isstruct(component) || ~isscalar(component)
        error('ISYMREG:InvalidPhysicalConstraintOptions', ...
            '%s options must be a scalar structure.',name);
    end
    enabled(index) = logical_option(component,'enable',true);
end

end

function weights = resolve_weights(options)

weights = ones(1,3);
if ~isfield(options,'weights') || isempty(options.weights)
    return
end
value = options.weights;
if isnumeric(value)
    if ~isreal(value) || numel(value) ~= 3 || any(~isfinite(value(:))) || any(value(:) < 0)
        error('ISYMREG:InvalidPhysicalConstraintOptions', ...
            'Numeric weights must contain three finite nonnegative values.');
    end
    weights = reshape(double(value),1,[]);
elseif isstruct(value) && isscalar(value)
    names = {'dimensions','monotonicity','conservation'};
    for index = 1:numel(names)
        if isfield(value,names{index}) && ~isempty(value.(names{index}))
            candidate = value.(names{index});
            if ~isnumeric(candidate) || ~isscalar(candidate) || ~isreal(candidate) || ...
                    ~isfinite(candidate) || candidate < 0
                error('ISYMREG:InvalidPhysicalConstraintOptions', ...
                    'Physical constraint weights must be finite and nonnegative.');
            end
            weights(index) = double(candidate);
        end
    end
else
    error('ISYMREG:InvalidPhysicalConstraintOptions', ...
        'weights must be a three-value vector or a scalar structure.');
end

end

function [probe_x,source] = resolve_probe_x(isr,global_options,component_options,component_name)

if isfield(component_options,'probe_x') && ~isempty(component_options.probe_x)
    probe_x = component_options.probe_x;
    source = [component_name '_probe_x'];
elseif isfield(global_options,'probe_x') && ~isempty(global_options.probe_x)
    probe_x = global_options.probe_x;
    source = 'explicit_probe_x';
elseif isfield(isr,'userdata') && isfield(isr.userdata,'xtrain') && ~isempty(isr.userdata.xtrain)
    probe_x = isr.userdata.xtrain;
    source = 'xtrain';
else
    error('ISYMREG:MissingPhysicalConstraintProbe', ...
        '%s constraints require explicit probe_x or userdata.xtrain.',component_name);
end
if ~isnumeric(probe_x) || ~ismatrix(probe_x) || ~isreal(probe_x) || ...
        any(~isfinite(probe_x(:))) || isempty(probe_x)
    error('ISYMREG:InvalidPhysicalConstraintProbe', ...
        'Physical constraint probes must be a nonempty finite real matrix.');
end
probe_x = double(probe_x);

end

function diagnostics = disabled_component(name)

diagnostics = struct('enabled',false,'violation',0,'component',name);

end

function value = logical_option(options,name,default_value)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
if ~(islogical(value) || isnumeric(value)) || ~isscalar(value) || ...
        ~isreal(value) || ~isfinite(double(value))
    error('ISYMREG:InvalidPhysicalConstraintOptions','%s must be a logical scalar.',name);
end
value = logical(value);

end
