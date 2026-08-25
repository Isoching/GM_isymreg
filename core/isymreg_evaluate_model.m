function fitness = isymreg_evaluate_model(isr,selector,knockout)

if nargin < 2 || isempty(selector)
    disp('Basic usage is isymreg_evaluate_model(isr,selector).');
    if nargout > 0
        fitness = [];
    end
    return;
end

if nargin < 3 || isempty(knockout)
    knockout = 0;
end

selector_text = selector;
if isstring(selector_text) && isscalar(selector_text)
    selector_text = char(selector_text);
end
if ischar(selector_text) && ismember(lower(strtrim(selector_text)),{'valbest','testbest'}) && ...
        ~isfield(isr.results,lower(strtrim(selector_text)))
    disp(['No ' lower(strtrim(selector_text)) ' results/data were found.']);
    fitness = [];
    return;
end

if is_regression_fitness(isr)
    [evaluation_strings,isr] = resolve_regression_target(isr,selector);
else
    [evaluation_strings,isr,available] = resolve_generic_target(isr,selector);
    if ~available
        fitness = [];
        return;
    end
end

if ~isempty(knockout) && any(knockout)
    evaluation_strings = isymreg_knockout_genes(evaluation_strings,knockout);
    isr.state.force_compute_theta = true;
    isr.userdata.showgraphs = true;
end

fitness = feval(isr.fitness.fitfun,evaluation_strings,isr);

function value = is_regression_fitness(isr)

value = isymreg_is_regression_fitness(isr);

function [evaluation_strings,isr] = resolve_regression_target(isr,selector)

model = isymreg_resolve_model(isr,selector);
evaluation_strings = model.evaluation_strings;

if ~isempty(model.population_index)
    isr.state.current_individual = model.population_index;
else
    isr.fitness.returnvalues{isr.state.current_individual} = model.coefficients;
end

function [evaluation_strings,isr,available] = resolve_generic_target(isr,selector)

available = true;

if isnumeric(selector)
    if ~isscalar(selector) || selector < 1 || selector > isr.runcontrol.pop_size || mod(selector,1)
        error('A valid population member ID must be entered, e.g. 1, 99 or ''best''.');
    end
    isr.state.current_individual = selector;
    evaluation_strings = isymreg_tree_to_eval_string(isr.pop{selector},isr);
    return;
end

if isstring(selector) && isscalar(selector)
    selector = char(selector);
end

if ischar(selector)
    result_name = lower(strtrim(selector));
    if ~ismember(result_name,{'best','selected','valbest','testbest'})
        error('Invalid argument.');
    end
    if ~isfield(isr.results,result_name)
        disp(['No ' result_name ' results/data were found.']);
        evaluation_strings = {};
        available = false;
        return;
    end
    result = isr.results.(result_name);
    if isfield(result,'eval_individual') && ~isempty(result.eval_individual)
        evaluation_strings = result.eval_individual;
    elseif isfield(result,'individual') && ~isempty(result.individual)
        evaluation_strings = isymreg_tree_to_eval_string(result.individual,isr);
    else
        error('The selected result does not contain an individual.');
    end
    if isfield(result,'returnvalues')
        isr.fitness.returnvalues{isr.state.current_individual} = result.returnvalues;
    end
    return;
end

if isstruct(selector) && isfield(selector,'source') && ...
        (strcmpi(selector.source,'isymreg_model_to_struct') || ...
        strcmpi(selector.source,'isymreg_genes_to_model'))
    evaluation_strings = isymreg_tree_to_eval_string(selector.genes.geneStrs,isr);
    isr.fitness.returnvalues{isr.state.current_individual} = selector.genes.geneWeights;
    return;
end

error('Invalid argument.');
