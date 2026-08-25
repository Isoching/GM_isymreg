function [expression_symbolic,gene_symbols,expression_latex,genes_latex] = isymreg_format_model(isr,selector,knockout,separate_bias,fast_mode,use_alias)

if nargin < 2
    disp('Usage: isymreg_format_model(isr,selector)');
    disp('The selector may be a population index, best, selected, valbest, testbest, a gene cell array, or a model structure.');
    return
end

if nargin < 3 || isempty(knockout)
    knockout = 0;
end

if nargin < 4 || isempty(separate_bias)
    separate_bias = false;
end

if nargin < 5 || isempty(fast_mode)
    fast_mode = false;
end

if nargin < 6 || isempty(use_alias)
    use_alias = true;
end

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to format a symbolic model.');
end

old_symbolic_version = verLessThan('matlab','7.7.0');
simplify_steps = 100;

if isstruct(selector)
    if ~isfield(selector,'source') || ~isfield(selector,'genes') || ~isfield(selector,'sym')
        error('The supplied model structure is incomplete.');
    end
    gene_expression_array = selector.genes.geneSyms;
    full_expression = selector.sym;
else
    if iscell(selector)
        [model_trees,evaluation_trees,weights] = resolve_custom_model(isr,selector);
        population_index = [];
    else
        resolved_model = isymreg_resolve_model(isr,selector);
        model_trees = resolved_model.encoded_genes;
        evaluation_trees = resolved_model.evaluation_strings;
        weights = resolved_model.coefficients;
        population_index = resolved_model.population_index;
    end

    if ~isempty(knockout) && any(knockout)
        evaluation_trees = isymreg_knockout_genes(evaluation_trees,knockout);
        model_trees = isymreg_knockout_genes(model_trees,knockout);
        isr.state.run_completed = false;
        if ~isempty(population_index)
            isr.state.current_individual = population_index;
        end
        [~,isr,weights] = feval(isr.fitness.fitfun,evaluation_trees,isr);
    end

    formatted_trees = isymreg_reformat_expression(isr,model_trees,use_alias);
    [full_expression,gene_expression_array] = build_expression(isr,formatted_trees,weights,separate_bias,simplify_steps,old_symbolic_version,fast_mode);
end

try
    simplified_expression = isymreg_simplify_symbolic(full_expression,2*simplify_steps,old_symbolic_version,fast_mode);
catch
    simplified_expression = full_expression;
end

if ~old_symbolic_version
    previous_precision = char(feval(symengine,'Pref::outputDigits'));
    evalin(symengine,'Pref::outputDigits(4)');
end

if nargout < 1
    display_expression(gene_expression_array,simplified_expression);
end

if nargout > 0
    expression_symbolic = simplified_expression;
end

if nargout > 1
    gene_symbols = gene_expression_array;
end

if nargout > 2
    expression_latex = ['y=' normalize_latex(latex(vpa(simplified_expression,4)))];
end

if nargout > 3
    genes_latex = build_genes_latex(gene_expression_array);
end

if ~old_symbolic_version
    evalin(symengine,['Pref::outputDigits(' previous_precision ')']);
end

function [model_trees,evaluation_trees,weights] = resolve_custom_model(isr,selector)

if numel(selector) < 2 || ~isnumeric(selector{end})
    error('A custom model cell array must end with its coefficient vector.');
end

model_trees = selector(1:end-1);
weights = selector{end};
evaluation_trees = isymreg_tree_to_eval_string(model_trees,isr);

if isempty(weights)
    if isr.genes.multigene
        error('No gene weights are available for the selected multigene model.');
    end
    weights = [0;1];
end

weights = weights(:);

if numel(weights) ~= numel(model_trees) + 1
    error('The number of model coefficients does not match the number of genes.');
end

function [full_expression,expression_array] = build_expression(isr,formatted_trees,weights,separate_bias,simplify_steps,old_symbolic_version,fast_mode)

gene_count = numel(formatted_trees);
bias_expression = isymreg_to_symbolic(isr,weights(1));
weighted_genes = cell(1,gene_count);

for gene_index = 1:gene_count
    weighted_genes{gene_index} = weights(gene_index+1) * isymreg_to_symbolic(isr,formatted_trees{gene_index});
end

full_expression = bias_expression;
for gene_index = 1:gene_count
    full_expression = full_expression + weighted_genes{gene_index};
end

if separate_bias
    expression_array = cell(1,gene_count+1);
    expression_array{1} = isymreg_simplify_symbolic(bias_expression,simplify_steps,old_symbolic_version,fast_mode);
    offset = 1;
else
    expression_array = cell(1,gene_count);
    expression_array{1} = isymreg_simplify_symbolic(bias_expression + weighted_genes{1},simplify_steps,old_symbolic_version,fast_mode);
    offset = 0;
end

for gene_index = 1+~separate_bias:gene_count
    expression_array{gene_index+offset} = isymreg_simplify_symbolic(weighted_genes{gene_index},simplify_steps,old_symbolic_version,fast_mode);
end

function display_expression(expression_array,full_expression)

if numel(expression_array) > 1
    disp(' ');
    disp('Simplified model terms');
    disp('----------------------');
    for term_index = 1:numel(expression_array)
        disp(['Term ' int2str(term_index)]);
        pretty(vpa(expression_array{term_index},4));
        disp(' ');
    end
end

disp('Simplified symbolic regression expression');
disp('-----------------------------------------');
pretty(vpa(full_expression,4));

function normalized = normalize_latex(value)

normalized = deblank(value);
normalized = regexprep(normalized,'x(\d+)','x_{$1}');

function output = build_genes_latex(expression_array)

rows = cell(1,numel(expression_array));

for expression_index = 1:numel(expression_array)
    term = normalize_latex(latex(vpa(expression_array{expression_index},4)));
    if expression_index == 1
        rows{expression_index} = ['y=&&' term];
    elseif ~isempty(term) && term(1) == '-'
        rows{expression_index} = ['&-&' term(2:end)];
    else
        rows{expression_index} = ['&+&' term];
    end
end

output = ['\begin{eqnarray*}' strjoin(rows,'\\') '\end{eqnarray*}'];
