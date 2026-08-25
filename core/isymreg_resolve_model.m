function model = isymreg_resolve_model(isr,selector)

if nargin < 2 || isempty(selector)
    if isfield(isr,'results') && isfield(isr.results,'selected')
        selector = 'selected';
    elseif isfield(isr,'results') && isfield(isr.results,'valbest')
        selector = 'valbest';
    else
        selector = 'best';
    end
end

if isstring(selector)
    if ~isscalar(selector)
        error('ISYMREG:InvalidModelSelector','The model selector must be a string scalar.');
    end
    selector = char(selector);
end

population_index = [];
stored_output_names = {};
constraint_violation = [];
physical = struct;
source_metadata = struct;

if isnumeric(selector)
    if ~isscalar(selector) || ~isreal(selector) || ~isfinite(selector) || ...
            selector < 1 || mod(selector,1) || ~isfield(isr,'pop') || selector > numel(isr.pop)
        error('ISYMREG:InvalidModelSelector','The population index must identify an available individual.');
    end
    population_index = selector;
    encoded_genes = isr.pop{selector};
    if ~isfield(isr,'fitness') || ~isfield(isr.fitness,'returnvalues') || ...
            selector > numel(isr.fitness.returnvalues)
        error('ISYMREG:MissingModelCoefficients','No coefficients are stored for the selected individual.');
    end
    coefficients = isr.fitness.returnvalues{selector};
    selector_name = sprintf('population_%d',selector);
    source = 'population';
    if isfield(isr.fitness,'constraint_violation') && ...
            numel(isr.fitness.constraint_violation) >= selector
        constraint_violation = isr.fitness.constraint_violation(selector);
    end
    if isfield(isr.fitness,'physical_diagnostics') && ...
            numel(isr.fitness.physical_diagnostics) >= selector
        if iscell(isr.fitness.physical_diagnostics)
            physical = isr.fitness.physical_diagnostics{selector};
        else
            physical = isr.fitness.physical_diagnostics(selector);
        end
    end
elseif ischar(selector)
    selector_name = lower(strtrim(selector));
    if ~ismember(selector_name,{'best','selected','valbest','testbest'})
        error('ISYMREG:InvalidModelSelector', ...
            'The selector must be best, selected, valbest, testbest, a population index, or a model structure.');
    end
    if ~isfield(isr,'results') || ~isfield(isr.results,selector_name)
        error('ISYMREG:UnavailableModelSelector','The requested model is not available in this run.');
    end
    selected_result = isr.results.(selector_name);
    if isfield(selected_result,'individual') && ~isempty(selected_result.individual)
        encoded_genes = selected_result.individual;
    elseif isfield(selected_result,'eval_individual') && ~isempty(selected_result.eval_individual)
        encoded_genes = selected_result.eval_individual;
    else
        error('ISYMREG:InvalidModel','The selected result does not contain gene expressions.');
    end
    if ~isfield(selected_result,'returnvalues')
        error('ISYMREG:MissingModelCoefficients','The selected result does not contain model coefficients.');
    end
    coefficients = selected_result.returnvalues;
    stored_output_names = extract_output_names(selected_result);
    [constraint_violation,physical,source_metadata] = ...
        extract_extensions(selected_result);
    source = 'results';
elseif isstruct(selector) && isscalar(selector)
    [encoded_genes,coefficients,stored_output_names] = resolve_struct_model(selector);
    [constraint_violation,physical,source_metadata] = extract_extensions(selector);
    selector_name = 'model_struct';
    source = 'model_struct';
else
    error('ISYMREG:InvalidModelSelector', ...
        'The selector must be best, selected, valbest, testbest, a population index, or a model structure.');
end

encoded_genes = normalize_gene_cells(encoded_genes);
evaluation_strings = isymreg_tree_to_eval_string(encoded_genes,isr);
evaluation_strings = reshape(evaluation_strings,1,[]);
coefficients = normalize_coefficients(coefficients,numel(encoded_genes),isr);
[output_count,output_names] = resolve_output_metadata( ...
    isr,size(coefficients,2),stored_output_names);
[input_count,input_names] = resolve_input_metadata(isr,evaluation_strings);
used_input_indices = scan_used_inputs(evaluation_strings,input_count);
used_input_names = input_names(used_input_indices);

model.selector = selector_name;
model.source = source;
model.population_index = population_index;
model.encoded_genes = encoded_genes;
model.evaluation_strings = evaluation_strings;
model.coefficients = coefficients;
model.output_count = output_count;
model.output_names = output_names;
model.output_name = output_names{1};
model.input_count = input_count;
model.input_names = input_names;
model.used_input_indices = used_input_indices;
model.used_input_names = used_input_names;
model.output_metadata = struct('name',output_names{1}, ...
    'names',{output_names},'count',output_count);
model.input_metadata = struct('count',input_count,'names',{input_names}, ...
    'used_indices',used_input_indices,'used_names',{used_input_names});
model.constraint_violation = constraint_violation;
model.physical = physical;
model.source_metadata = source_metadata;

function [encoded_genes,coefficients,output_names] = resolve_struct_model(selector)

output_names = {};
if isfield(selector,'encoded_genes')
    encoded_genes = selector.encoded_genes;
elseif isfield(selector,'genes') && isstruct(selector.genes) && isfield(selector.genes,'geneStrs')
    encoded_genes = selector.genes.geneStrs;
elseif isfield(selector,'individual')
    encoded_genes = selector.individual;
elseif isfield(selector,'evaluation_strings')
    encoded_genes = selector.evaluation_strings;
else
    error('ISYMREG:InvalidModel','The supplied model structure does not contain gene expressions.');
end

if isfield(selector,'coefficients')
    coefficients = selector.coefficients;
elseif isfield(selector,'genes') && isstruct(selector.genes) && isfield(selector.genes,'geneWeights')
    coefficients = selector.genes.geneWeights;
elseif isfield(selector,'returnvalues')
    coefficients = selector.returnvalues;
else
    error('ISYMREG:MissingModelCoefficients','The supplied model structure does not contain coefficients.');
end

if isfield(selector,'output_names') && ~isempty(selector.output_names)
    output_names = selector.output_names;
elseif isfield(selector,'output_metadata') && ...
        isstruct(selector.output_metadata) && ...
        isfield(selector.output_metadata,'names') && ...
        ~isempty(selector.output_metadata.names)
    output_names = selector.output_metadata.names;
elseif isfield(selector,'outputs') && ~isempty(selector.outputs)
    output_names = selector.outputs;
elseif isfield(selector,'output_name')
    output_names = selector.output_name;
elseif isfield(selector,'output') && (ischar(selector.output) || ...
        (isstring(selector.output) && isscalar(selector.output)))
    output_names = selector.output;
end

function genes = normalize_gene_cells(genes)

if ischar(genes)
    genes = {genes};
elseif isstring(genes)
    genes = cellstr(genes(:))';
elseif iscell(genes)
    genes = reshape(genes,1,[]);
else
    error('ISYMREG:InvalidModel','Model genes must be supplied as text.');
end

for gene_index = 1:numel(genes)
    if isstring(genes{gene_index}) && isscalar(genes{gene_index})
        genes{gene_index} = char(genes{gene_index});
    end
    if ~ischar(genes{gene_index}) || size(genes{gene_index},1) > 1
        error('ISYMREG:InvalidModel','Every model gene must be a character vector or string scalar.');
    end
end

function coefficients = normalize_coefficients(coefficients,gene_count,isr)

if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end
if isempty(coefficients) && isfield(isr,'genes') && isfield(isr.genes,'multigene') && ...
        ~isr.genes.multigene && gene_count == 1
    coefficients = [0;1];
end
if isvector(coefficients)
    coefficients = coefficients(:);
end
if ~isnumeric(coefficients) || ~ismatrix(coefficients) || isempty(coefficients) || ...
        ~isreal(coefficients) || ...
        any(~isfinite(coefficients(:)))
    error('ISYMREG:InvalidModelCoefficients', ...
        'Model coefficients must be a finite real numeric matrix.');
end
if size(coefficients,1) ~= gene_count + 1
    error('ISYMREG:CoefficientCountMismatch', ...
        'Each output coefficient column must contain one bias and one coefficient per gene.');
end

function [input_count,input_names] = resolve_input_metadata(isr,evaluation_strings)

input_count = 0;
if isfield(isr,'nodes') && isfield(isr.nodes,'inputs') && ...
        isfield(isr.nodes.inputs,'num_inp') && ~isempty(isr.nodes.inputs.num_inp)
    input_count = double(isr.nodes.inputs.num_inp);
elseif isfield(isr,'userdata') && isfield(isr.userdata,'xtrain')
    input_count = size(isr.userdata.xtrain,2);
end

expression_indices = scan_expression_indices(evaluation_strings);
if ~isempty(expression_indices)
    input_count = max(input_count,max(expression_indices));
end

input_names = cell(1,input_count);
stored_names = {};
if isfield(isr,'nodes') && isfield(isr.nodes,'inputs') && isfield(isr.nodes.inputs,'names')
    stored_names = isr.nodes.inputs.names;
    if isstring(stored_names)
        stored_names = cellstr(stored_names);
    elseif ischar(stored_names)
        stored_names = {stored_names};
    end
end

for input_index = 1:input_count
    if iscell(stored_names) && input_index <= numel(stored_names) && ...
            ~isempty(stored_names{input_index})
        input_names{input_index} = strtrim(char(stored_names{input_index}));
    else
        input_names{input_index} = ['x' num2str(input_index)];
    end
end

function indices = scan_used_inputs(evaluation_strings,input_count)

indices = scan_expression_indices(evaluation_strings);
indices = unique(indices(indices >= 1 & indices <= input_count));

function indices = scan_expression_indices(evaluation_strings)

tokens = regexp(strjoin(evaluation_strings,' '), ...
    '(?<![A-Za-z0-9_])x(\d+)(?![A-Za-z0-9_])','tokens');
if isempty(tokens)
    indices = [];
else
    indices = cellfun(@(token) str2double(token{1}),tokens);
end

function [output_count,output_names] = resolve_output_metadata( ...
        isr,output_count,stored_output_names)

overrides = struct;
if ~isempty(stored_output_names)
    overrides.output_names = stored_output_names;
end
options = isymreg_regression_output_options(isr,output_count,overrides);
output_names = options.output_names;

function output_names = extract_output_names(value)

output_names = {};
if isfield(value,'output_names') && ~isempty(value.output_names)
    output_names = value.output_names;
elseif isfield(value,'output_metadata') && isstruct(value.output_metadata) && ...
        isfield(value.output_metadata,'names') && ...
        ~isempty(value.output_metadata.names)
    output_names = value.output_metadata.names;
elseif isfield(value,'outputs') && ~isempty(value.outputs)
    output_names = value.outputs;
elseif isfield(value,'output_name') && ~isempty(value.output_name)
    output_names = value.output_name;
elseif isfield(value,'output') && ~isempty(value.output)
    output_names = value.output;
end

function [constraint_violation,physical,metadata] = extract_extensions(value)

constraint_violation = [];
physical = struct;
metadata = struct;
if isfield(value,'constraint_violation')
    constraint_violation = value.constraint_violation;
end
if isfield(value,'physical') && isstruct(value.physical)
    physical = value.physical;
elseif isfield(value,'details') && isstruct(value.details) && ...
        isfield(value.details,'physical') && isstruct(value.details.physical)
    physical = value.details.physical;
end
metadata_fields = {'signature','canonical_identity','selection_basis', ...
    'provenance','pareto_rank','crowding_distance','details'};
for field_index = 1:numel(metadata_fields)
    name = metadata_fields{field_index};
    if isfield(value,name)
        metadata.(name) = value.(name);
    end
end
