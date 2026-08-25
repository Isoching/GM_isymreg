function [gene_dimensions,violation,diagnostics] = isymreg_analyze_dimensions(isr,gene_expressions,options)

if nargin < 3 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidDimensionOptions','Dimension options must be a scalar structure.');
end

expressions = normalize_expressions(gene_expressions,isr);
input_dimensions = required_numeric_matrix(options,'input_dimensions');
base_count = size(input_dimensions,2);
tolerance = numeric_option(options,'tolerance',1e-12,0,Inf);
unknown_policy = text_option(options,'unknown_policy','violation', ...
    {'violation','ignore','error'});
custom_rules = struct_option(options,'custom_rules',struct());
format = text_option(options,'expression_format','auto',{'auto','encoded','decoded'});

gene_count = numel(expressions);
gene_dimensions = nan(gene_count,base_count);
events = empty_events(base_count);
checks = 0;
registry = [];

for gene_index = 1:gene_count
    if isempty(registry)
        [program,registry] = isymreg_compile_expression(isr,expressions{gene_index},format);
    else
        program = isymreg_compile_expression(isr,expressions{gene_index},format,registry);
    end
    if any(program.input_indices > size(input_dimensions,1))
        error('ISYMREG:InputDimensionMismatch', ...
            'Gene %d references an input without a dimension declaration.',gene_index);
    end
    [dimension,known,gene_events,gene_checks] = propagate_node( ...
        program.ast,input_dimensions,zeros(0,base_count),registry,custom_rules, ...
        unknown_policy,tolerance,gene_index);
    if known
        gene_dimensions(gene_index,:) = dimension;
    end
    events = [events;gene_events];
    checks = checks + gene_checks;
end

[expected_events,expected_checks] = check_expected_gene_dimensions( ...
    gene_dimensions,options,tolerance);
events = [events;expected_events];
checks = checks + expected_checks;

[output_events,output_checks,output_diagnostics] = check_output_dimensions( ...
    gene_dimensions,options,tolerance);
events = [events;output_events];
checks = checks + output_checks;

magnitudes = [events.magnitude];
if isempty(magnitudes)
    violation = 0;
else
    violation = sum(magnitudes) / max(1,checks);
end
diagnostics = struct;
diagnostics.enabled = true;
diagnostics.violation = violation;
diagnostics.gene_dimensions = gene_dimensions;
diagnostics.input_dimensions = input_dimensions;
diagnostics.base_dimension_count = base_count;
diagnostics.check_count = checks;
diagnostics.violation_count = sum(magnitudes > tolerance);
diagnostics.events = events;
diagnostics.unknown_policy = unknown_policy;
diagnostics.output_check = output_diagnostics;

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
for index = 1:numel(expressions)
    if isstring(expressions{index}) && isscalar(expressions{index})
        expressions{index} = char(expressions{index});
    end
    if ~ischar(expressions{index}) || size(expressions{index},1) > 1
        error('ISYMREG:InvalidGeneExpressions','Every gene must be a text scalar.');
    end
end

end

function [dimension,known,events,checks] = propagate_node(node,input_dimensions,formal_dimensions,registry,custom_rules,unknown_policy,tolerance,gene_index)

base_count = size(input_dimensions,2);
events = empty_events(base_count);
checks = 0;

switch node.kind
    case 'constant'
        dimension = zeros(1,base_count);
        known = true;
        return
    case 'input'
        dimension = input_dimensions(node.index,:);
        known = true;
        return
    case 'formal'
        if node.index > size(formal_dimensions,1)
            error('ISYMREG:InvalidADFDimension','ADF formal input %d is unavailable.',node.index);
        end
        dimension = formal_dimensions(node.index,:);
        known = all(isfinite(dimension));
        return
    case 'call'
        child_count = numel(node.children);
        child_dimensions = nan(child_count,base_count);
        child_known = false(child_count,1);
        for child_index = 1:child_count
            [child_dimensions(child_index,:),child_known(child_index),child_events,child_checks] = ...
                propagate_node(node.children{child_index},input_dimensions,formal_dimensions, ...
                registry,custom_rules,unknown_policy,tolerance,gene_index);
            events = [events;child_events];
            checks = checks + child_checks;
        end
    otherwise
        error('ISYMREG:InvalidExpressionAST','Unsupported AST node kind %s.',node.kind);
end

if node.entry_index > 0 && registry.entries(node.entry_index).is_adf
    [dimension,known,adf_events,adf_checks] = propagate_node( ...
        registry.entries(node.entry_index).adf_ast,input_dimensions,child_dimensions, ...
        registry,custom_rules,unknown_policy,tolerance,gene_index);
    events = [events;adf_events];
    checks = checks + adf_checks;
    return
end

name = lower(node.name);
if isfield(custom_rules,name)
    [dimension,known,rule_events,rule_checks] = apply_custom_rule( ...
        custom_rules.(name),child_dimensions,node,base_count,tolerance,gene_index);
    events = [events;rule_events];
    checks = checks + rule_checks;
    return
end

switch name
    case {'plus','minus','add3','max','min','maxx','minx','hypot','mod','rem'}
        [dimension,known,rule_events,rule_checks] = same_dimension_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index);
    case {'times','mtimes','mult3'}
        known = all(child_known);
        if known
            dimension = sum(child_dimensions,1);
        else
            dimension = nan(1,base_count);
        end
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'rdivide','mrdivide','pdiv'}
        known = numel(child_known) == 2 && all(child_known);
        if known
            dimension = child_dimensions(1,:) - child_dimensions(2,:);
        else
            dimension = nan(1,base_count);
        end
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'square'}
        [dimension,known] = scaled_dimension(child_dimensions,child_known,2,base_count);
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'cube'}
        [dimension,known] = scaled_dimension(child_dimensions,child_known,3,base_count);
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'sqrt','psqroot'}
        [dimension,known] = scaled_dimension(child_dimensions,child_known,0.5,base_count);
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'power','mpower'}
        [dimension,known,rule_events,rule_checks] = power_dimension_rule( ...
            node,child_dimensions,child_known,tolerance,gene_index,base_count);
    case {'uminus','uplus','neg','abs','conj','real'}
        [dimension,known] = first_dimension(child_dimensions,child_known,base_count);
        rule_events = empty_events(base_count);
        rule_checks = 0;
    case {'exp','pexp','negexp','log','log10','log2','plog','sin','cos','tan', ...
            'asin','acos','atan','sinh','cosh','tanh','gauss'}
        [dimension,known,rule_events,rule_checks] = dimensionless_input_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index,base_count);
    case {'atan2'}
        [~,~,same_events,same_checks] = same_dimension_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index);
        dimension = zeros(1,base_count);
        known = all(child_known);
        rule_events = same_events;
        rule_checks = same_checks;
    case {'gth','lth','thresh'}
        [~,~,rule_events,rule_checks] = same_dimension_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index);
        dimension = zeros(1,base_count);
        known = all(child_known);
    case {'iflte'}
        [dimension,known,rule_events,rule_checks] = conditional_dimension_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index,base_count);
    case {'isymreg_logic_and','isymreg_logic_or','isymreg_logic_not'}
        [dimension,known,rule_events,rule_checks] = dimensionless_input_rule( ...
            child_dimensions,child_known,name,tolerance,gene_index,base_count);
    case {'step','sign'}
        dimension = zeros(1,base_count);
        known = all(child_known);
        rule_events = empty_events(base_count);
        rule_checks = 0;
    otherwise
        [dimension,known,rule_events,rule_checks] = unknown_dimension_rule( ...
            name,unknown_policy,base_count,gene_index);
end
events = [events;rule_events];
checks = checks + rule_checks;

end

function [dimension,known,events,checks] = same_dimension_rule(child_dimensions,child_known,name,tolerance,gene_index)

base_count = size(child_dimensions,2);
events = empty_events(base_count);
checks = max(0,size(child_dimensions,1)-1);
known = all(child_known);
if isempty(child_dimensions)
    dimension = zeros(1,base_count);
    known = true;
    return
end
dimension = child_dimensions(1,:);
for child_index = 2:size(child_dimensions,1)
    if child_known(1) && child_known(child_index)
        magnitude = dimension_mismatch(dimension,child_dimensions(child_index,:),tolerance);
        if magnitude > 0
            events(end+1,1) = make_event(gene_index,name, ...
                'additive_dimension_mismatch',magnitude,dimension,child_dimensions(child_index,:));
        end
    end
end
if ~known
    dimension = nan(1,base_count);
end

end

function [dimension,known] = scaled_dimension(child_dimensions,child_known,factor,base_count)

known = numel(child_known) == 1 && all(child_known);
if known
    dimension = factor .* child_dimensions(1,:);
else
    dimension = nan(1,base_count);
end

end

function [dimension,known] = first_dimension(child_dimensions,child_known,base_count)

known = ~isempty(child_known) && child_known(1);
if known
    dimension = child_dimensions(1,:);
else
    dimension = nan(1,base_count);
end

end

function [dimension,known,events,checks] = power_dimension_rule(node,child_dimensions,child_known,tolerance,gene_index,base_count)

events = empty_events(base_count);
checks = 1;
literal_exponent = numel(node.children) == 2 && strcmp(node.children{2}.kind,'constant');
if ~literal_exponent
    dimension = nan(1,base_count);
    known = false;
    events(end+1,1) = make_event(gene_index,node.name, ...
        'power_exponent_must_be_constant',1,zeros(1,base_count),child_dimensions(2,:));
    return
end
if ~child_known(1)
    dimension = nan(1,base_count);
    known = false;
    return
end
exponent = node.children{2}.value;
dimension = exponent .* child_dimensions(1,:);
known = true;
if child_known(2)
    magnitude = dimension_mismatch(zeros(1,base_count),child_dimensions(2,:),tolerance);
    if magnitude > 0
        events(end+1,1) = make_event(gene_index,node.name, ...
            'power_exponent_must_be_dimensionless',magnitude,zeros(1,base_count),child_dimensions(2,:));
    end
end

end

function [dimension,known,events,checks] = dimensionless_input_rule(child_dimensions,child_known,name,tolerance,gene_index,base_count)

events = empty_events(base_count);
checks = size(child_dimensions,1);
for child_index = 1:size(child_dimensions,1)
    if child_known(child_index)
        magnitude = dimension_mismatch(zeros(1,base_count),child_dimensions(child_index,:),tolerance);
        if magnitude > 0
            events(end+1,1) = make_event(gene_index,name, ...
                'argument_must_be_dimensionless',magnitude,zeros(1,base_count),child_dimensions(child_index,:));
        end
    end
end
dimension = zeros(1,base_count);
known = all(child_known);

end

function [dimension,known,events,checks] = conditional_dimension_rule(child_dimensions,child_known,name,tolerance,gene_index,base_count)

events = empty_events(base_count);
checks = 2;
if size(child_dimensions,1) ~= 4
    error('ISYMREG:InvalidDimensionRule','iflte must have four inputs.');
end
first_magnitude = 0;
second_magnitude = 0;
if child_known(1) && child_known(2)
    first_magnitude = dimension_mismatch(child_dimensions(1,:),child_dimensions(2,:),tolerance);
end
if child_known(3) && child_known(4)
    second_magnitude = dimension_mismatch(child_dimensions(3,:),child_dimensions(4,:),tolerance);
end
if first_magnitude > 0
    events(end+1,1) = make_event(gene_index,name, ...
        'condition_dimension_mismatch',first_magnitude,child_dimensions(1,:),child_dimensions(2,:));
end
if second_magnitude > 0
    events(end+1,1) = make_event(gene_index,name, ...
        'branch_dimension_mismatch',second_magnitude,child_dimensions(3,:),child_dimensions(4,:));
end
known = child_known(3) && child_known(4);
if known
    dimension = child_dimensions(3,:);
else
    dimension = nan(1,base_count);
end

end

function [dimension,known,events,checks] = apply_custom_rule(rule,child_dimensions,node,base_count,tolerance,gene_index)

events = empty_events(base_count);
checks = 1;
if isnumeric(rule)
    dimension = reshape(double(rule),1,[]);
    magnitude = 0;
    reason = 'custom_fixed_dimension';
elseif isa(rule,'function_handle')
    [dimension,magnitude,reason] = rule(child_dimensions,node);
else
    error('ISYMREG:InvalidDimensionRule', ...
        'Custom rule %s must be a function handle or numeric dimension vector.',node.name);
end
if ~isnumeric(dimension) || ~isreal(dimension) || numel(dimension) ~= base_count
    error('ISYMREG:InvalidDimensionRule', ...
        'Custom rule %s returned an invalid dimension vector.',node.name);
end
dimension = reshape(double(dimension),1,[]);
known = all(isfinite(dimension));
if isempty(magnitude)
    magnitude = 0;
end
if ~isnumeric(magnitude) || ~isscalar(magnitude) || ~isreal(magnitude) || ...
        ~isfinite(magnitude) || magnitude < 0
    error('ISYMREG:InvalidDimensionRule', ...
        'Custom rule %s returned an invalid violation.',node.name);
end
if isstring(reason) && isscalar(reason)
    reason = char(reason);
end
if ~ischar(reason)
    reason = 'custom_dimension_rule';
end
if magnitude > tolerance
    events(end+1,1) = make_event(gene_index,node.name,reason,magnitude, ...
        nan(1,base_count),dimension);
end

end

function [dimension,known,events,checks] = unknown_dimension_rule(name,policy,base_count,gene_index)

dimension = nan(1,base_count);
known = false;
checks = 1;
events = empty_events(base_count);
switch policy
    case 'error'
        error('ISYMREG:UnknownDimensionRule', ...
            'No dimension rule is registered for function %s.',name);
    case 'violation'
        events(end+1,1) = make_event(gene_index,name,'unknown_dimension_rule',1, ...
            nan(1,base_count),nan(1,base_count));
    case 'ignore'
        events(end+1,1) = make_event(gene_index,name,'unknown_dimension_rule_ignored',0, ...
            nan(1,base_count),nan(1,base_count));
end

end

function [events,checks] = check_expected_gene_dimensions(gene_dimensions,options,tolerance)

base_count = size(gene_dimensions,2);
events = empty_events(base_count);
checks = 0;
if ~isfield(options,'expected_gene_dimensions') || isempty(options.expected_gene_dimensions)
    return
end
expected = options.expected_gene_dimensions;
if ~isnumeric(expected) || ~isreal(expected) || any(~isfinite(expected(:))) || ...
        size(expected,2) ~= base_count
    error('ISYMREG:InvalidDimensionOptions', ...
        'expected_gene_dimensions must have one column per base dimension.');
end
if size(expected,1) == 1 && size(gene_dimensions,1) > 1
    expected = repmat(expected,size(gene_dimensions,1),1);
end
if size(expected,1) ~= size(gene_dimensions,1)
    error('ISYMREG:InvalidDimensionOptions', ...
        'expected_gene_dimensions must have one row per gene.');
end
for gene_index = 1:size(gene_dimensions,1)
    checks = checks + 1;
    if all(isfinite(gene_dimensions(gene_index,:)))
        magnitude = dimension_mismatch(expected(gene_index,:),gene_dimensions(gene_index,:),tolerance);
        if magnitude > 0
            events(end+1,1) = make_event(gene_index,'model_gene', ...
                'gene_output_dimension_mismatch',magnitude,expected(gene_index,:),gene_dimensions(gene_index,:));
        end
    end
end

end

function [events,checks,diagnostics] = check_output_dimensions(gene_dimensions,options,tolerance)

base_count = size(gene_dimensions,2);
events = empty_events(base_count);
checks = 0;
diagnostics = struct('enabled',false,'policy','none','checked_terms',0);
if ~isfield(options,'output_dimensions') || isempty(options.output_dimensions)
    return
end
output_dimensions = options.output_dimensions;
if ~isnumeric(output_dimensions) || ~isreal(output_dimensions) || ...
        any(~isfinite(output_dimensions(:))) || size(output_dimensions,2) ~= base_count
    error('ISYMREG:InvalidDimensionOptions', ...
        'output_dimensions must have one column per base dimension.');
end
policy = text_option(options,'coefficient_policy','dimensionless', ...
    {'dimensionless','explicit','free'});
diagnostics.enabled = true;
diagnostics.policy = policy;
if strcmp(policy,'free')
    return
end
if ~isfield(options,'coefficients') || isempty(options.coefficients)
    error('ISYMREG:InvalidDimensionOptions', ...
        'Output dimension checks require the model coefficients.');
end
coefficients = normalize_coefficient_matrix(options.coefficients,size(gene_dimensions,1));
output_count = size(coefficients,2);
if size(output_dimensions,1) == 1 && output_count > 1
    output_dimensions = repmat(output_dimensions,output_count,1);
end
if size(output_dimensions,1) ~= output_count
    error('ISYMREG:InvalidDimensionOptions', ...
        'output_dimensions must have one row per output.');
end
term_dimensions = [zeros(1,base_count);gene_dimensions];
if strcmp(policy,'dimensionless')
    coefficient_dimensions = zeros(size(term_dimensions,1),base_count,output_count);
else
    if ~isfield(options,'coefficient_dimensions') || isempty(options.coefficient_dimensions)
        error('ISYMREG:InvalidDimensionOptions', ...
            'Explicit coefficient dimensions were requested but not supplied.');
    end
    coefficient_dimensions = normalize_coefficient_dimensions( ...
        options.coefficient_dimensions,size(term_dimensions,1),base_count,output_count);
end
active_tolerance = numeric_option(options,'active_coefficient_tolerance',0,0,Inf);
for output_index = 1:output_count
    for term_index = 1:size(term_dimensions,1)
        if abs(coefficients(term_index,output_index)) <= active_tolerance
            continue
        end
        checks = checks + 1;
        diagnostics.checked_terms = diagnostics.checked_terms + 1;
        actual = term_dimensions(term_index,:) + coefficient_dimensions(term_index,:,output_index);
        if all(isfinite(actual))
            magnitude = dimension_mismatch(output_dimensions(output_index,:),actual,tolerance);
            if magnitude > 0
                events(end+1,1) = make_event(max(0,term_index-1), ...
                    'linear_model','model_output_dimension_mismatch',magnitude, ...
                    output_dimensions(output_index,:),actual);
            end
        end
    end
end

end

function dimensions = normalize_coefficient_dimensions(value,term_count,base_count,output_count)

if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:)))
    error('ISYMREG:InvalidDimensionOptions','coefficient_dimensions must be finite and real.');
end
if ismatrix(value) && isequal(size(value),[term_count base_count])
    dimensions = repmat(reshape(value,term_count,base_count,1),1,1,output_count);
elseif ndims(value) == 3 && isequal(size(value),[term_count base_count output_count])
    dimensions = value;
else
    error('ISYMREG:InvalidDimensionOptions', ...
        'coefficient_dimensions must be terms-by-base-dimensions, optionally by outputs.');
end

end

function coefficients = normalize_coefficient_matrix(value,gene_count)

if iscell(value)
    try
        value = cell2mat(cellfun(@(item) item(:),value(:)','UniformOutput',false));
    catch
        error('ISYMREG:InvalidModelCoefficients','Coefficient cells must contain equal-length numeric vectors.');
    end
end
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:)))
    error('ISYMREG:InvalidModelCoefficients','Coefficients must be finite real values.');
end
if isvector(value)
    value = value(:);
end
if size(value,1) ~= gene_count + 1
    error('ISYMREG:CoefficientCountMismatch', ...
        'Coefficients must contain one bias and one value per gene for every output.');
end
coefficients = double(value);

end

function magnitude = dimension_mismatch(expected,actual,tolerance)

difference = sum(abs(expected-actual));
if difference <= tolerance
    magnitude = 0;
else
    magnitude = min(1,difference / max([1 sum(abs(expected)) sum(abs(actual))]));
end

end

function event = make_event(gene_index,node,reason,magnitude,expected,actual)

event = struct('gene_index',gene_index,'node',char(node),'reason',char(reason), ...
    'magnitude',double(magnitude),'expected',expected,'actual',actual);

end

function events = empty_events(base_count)

template = make_event(0,'','',0,nan(1,base_count),nan(1,base_count));
events = repmat(template,0,1);

end

function value = required_numeric_matrix(options,name)

if ~isfield(options,name) || isempty(options.(name))
    error('ISYMREG:InvalidDimensionOptions','%s is required.',name);
end
value = options.(name);
if ~isnumeric(value) || ~ismatrix(value) || ~isreal(value) || any(~isfinite(value(:)))
    error('ISYMREG:InvalidDimensionOptions','%s must be a finite real numeric matrix.',name);
end
value = double(value);

end

function value = numeric_option(options,name,default_value,minimum,maximum)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value) || ...
        value < minimum || value > maximum
    error('ISYMREG:InvalidDimensionOptions','%s is outside its valid range.',name);
end
value = double(value);

end

function value = text_option(options,name,default_value,allowed)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) > 1
    error('ISYMREG:InvalidDimensionOptions','%s must be a text scalar.',name);
end
value = lower(strtrim(value));
if ~ismember(value,allowed)
    error('ISYMREG:InvalidDimensionOptions','%s has an unsupported value.',name);
end

end

function value = struct_option(options,name,default_value)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
if ~isstruct(value) || ~isscalar(value)
    error('ISYMREG:InvalidDimensionOptions','%s must be a scalar structure.',name);
end

end
