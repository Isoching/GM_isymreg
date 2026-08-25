function isr_model = isymreg_model_to_struct(isr,selector,toolbox_statistics,create_symbols,include_structure,fast_symbolic_mode)

if nargin < 2
    isr_model.valid = false;
    isr_model.invalidReason = 'Usage: model = isymreg_model_to_struct(isr,selector)';
    return
end

if ~isymreg_is_regression_fitness(isr)
    error('isymreg_model_to_struct supports multigene symbolic regression models only.');
end

if nargin < 6 || isempty(fast_symbolic_mode)
    fast_symbolic_mode = false;
end
if nargin < 5 || isempty(include_structure)
    include_structure = true;
end
if nargin < 4 || isempty(create_symbols)
    create_symbols = true;
end
if nargin < 3 || isempty(toolbox_statistics)
    toolbox_statistics = false;
end

empty_stats = empty_dataset_stats();
isr_model.train = empty_stats;
isr_model.val = empty_stats;
isr_model.test = empty_stats;
isr_model.valid = false;
isr_model.invalidReason = '';

if iscell(selector)
    encoded_genes = reshape(selector,1,[]);
    try
        evaluation_strings = isymreg_tree_to_eval_string(encoded_genes,isr);
    catch exception
        isr_model.invalidReason = exception.message;
        return
    end
    isr.state.force_compute_theta = true;
    isr.state.run_completed = false;
    isr.userdata.showgraphs = false;
    [fitness,isr,coefficients] = feval(isr.fitness.fitfun,evaluation_strings,isr);
    if isinf(fitness)
        isr_model.invalidReason = 'Supplied gene list gave non-finite values for predictions of training data';
        return
    end
    custom_model.encoded_genes = encoded_genes;
    custom_model.coefficients = coefficients;
    try
        resolved_model = isymreg_resolve_model(isr,custom_model);
    catch exception
        isr_model.invalidReason = exception.message;
        return
    end
else
    try
        resolved_model = isymreg_resolve_model(isr,selector);
    catch exception
        isr_model.invalidReason = selector_failure_reason(selector,exception);
        return
    end
end

encoded_genes = resolved_model.encoded_genes;
evaluation_strings = resolved_model.evaluation_strings;
coefficients = resolved_model.coefficients;
warning_state = warning;
warning_cleanup = onCleanup(@() warning(warning_state));
warning('off','all');
isr_model = build_regression_dataset_stats( ...
    isr_model,evaluation_strings,isr,coefficients,toolbox_statistics, ...
    resolved_model.output_names,resolved_model);
clear warning_cleanup

isr_model.output = resolved_model.output_name;
isr_model.outputs = resolved_model.output_names;
isr_model.output_names = resolved_model.output_names;
isr_model.numOutputs = resolved_model.output_count;
if include_structure
    isr_model.numNodes = isymreg_tree_node_count(encoded_genes);
    isr_model.expComplexity = isymreg_tree_complexity(encoded_genes);
    isr_model.inputs = resolved_model.used_input_names;
    isr_model.numInputs = numel(isr_model.inputs);
    max_depth = 1;
    for gene_index = 1:numel(encoded_genes)
        max_depth = max(max_depth,isymreg_tree_depth(encoded_genes{gene_index}));
    end
    isr_model.maxDepth = max_depth;
end

if create_symbols && resolved_model.output_count == 1 && ...
        isr.info.toolbox.symbolic()
    symbolic_selector = [encoded_genes {coefficients}];
    [isr_model.sym,isr_model.genes.geneSyms] = ...
        isymreg_model_to_symbolic(isr,symbolic_selector,fast_symbolic_mode,true);
else
    isr_model.sym = [];
    isr_model.genes.geneSyms = [];
end

isr_model.about = 'A struct representing a multigene regression model.';
isr_model.genes.geneStrs = encoded_genes;
isr_model.genes.evaluation_strings = evaluation_strings;
isr_model.genes.geneWeights = coefficients;
isr_model.genes.shared = true;
isr_model.constraint_violation = resolved_model.constraint_violation;
isr_model.physical = resolved_model.physical;
isr_model.source_metadata = resolved_model.source_metadata;
isr_model = orderfields(isr_model);
isr_model.source = 'isymreg_model_to_struct';

function dataset = empty_dataset_stats()

dataset.r2 = 0;
dataset.rmse = Inf;
dataset.mse = Inf;
dataset.sse = Inf;
dataset.mae = Inf;
dataset.maxe = Inf;
dataset.r = NaN;
dataset.err = [];
dataset.ypred = [];
dataset.ypred_genes = [];
dataset.gene_outputs = [];
dataset.datapoints = [];
dataset.warning = false;
dataset.warningReason = '';
dataset.aggregate = struct;
dataset.per_output = struct;
dataset.output_count = 0;
dataset.output_names = {};
dataset.output_weights = [];
dataset.output_scale = [];

function reason = selector_failure_reason(selector,exception)

if isnumeric(selector)
    reason = 'Invalid model index supplied.';
    return
end
if isstring(selector) && isscalar(selector)
    selector = char(selector);
end
if ischar(selector)
    if strcmpi(selector,'valbest') && strcmp(exception.identifier,'ISYMREG:UnavailableModelSelector')
        reason = 'No validation data was found.';
        return
    end
    if strcmpi(selector,'testbest') && strcmp(exception.identifier,'ISYMREG:UnavailableModelSelector')
        reason = 'No test data was found.';
        return
    end
end
reason = exception.message;

function isr_model = build_regression_dataset_stats( ...
        isr_model,evaluation_strings,isr,coefficients,toolbox_statistics, ...
        output_names,resolved_model)

if nargin < 5
    toolbox_statistics = false;
end
if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end
if isvector(coefficients)
    coefficients = coefficients(:);
end
isr_model.valid = true;
isr_model.invalidReason = '';

if ~isnumeric(coefficients) || ~ismatrix(coefficients) || ...
        size(coefficients,1) ~= numel(evaluation_strings)+1 || ...
        any(~isfinite(coefficients(:))) || ~isreal(coefficients)
    isr_model.valid = false;
    isr_model.invalidReason = 'Empty gene weights vector: probably because model output contained complex or non-finite values on training data.';
    return
end

overrides.output_names = output_names;
output_options = isymreg_regression_output_options( ...
    isr,size(coefficients,2),overrides);

gene_count = numel(evaluation_strings);
isr_model.genes.num_genes = gene_count;
partitions = isymreg_dataset_partitions(isr,{'train','validation'});
training_design = [];

for partition_index = 1:numel(partitions)
    partition = partitions(partition_index);
    model_key = partition.model_key;
    if strcmp(model_key,'test')
        isr_model.(model_key) = stored_test_dataset( ...
            isr_model.(model_key),isr,resolved_model,coefficients);
        continue
    end
    if ~partition.available
        if strcmp(model_key,'train')
            isr_model.valid = false;
            isr_model.invalidReason = partition.message;
            return
        end
        isr_model.(model_key).rmse = Inf;
        isr_model.(model_key).warning = true;
        isr_model.(model_key).warningReason = missing_partition_reason(model_key,partition.message);
        continue
    end
    isr_model.(model_key).datapoints = size(partition.response,1);

    try
        [design_matrix,gene_outputs] = ...
            isymreg_evaluate_genes(isr,evaluation_strings,partition.inputs, ...
            struct('partition',partition.key,'expression_format','decoded'));
    catch exception
        if strcmp(model_key,'train')
            isr_model.valid = false;
            isr_model.invalidReason = ['Invalid gene output values on training data: ' exception.message];
            return
        end
        isr_model.(model_key).rmse = Inf;
        isr_model.(model_key).warning = true;
        isr_model.(model_key).warningReason = ...
            ['Invalid predictions on ' partition.title ' data: ' exception.message];
        continue
    end

    isr_model.(model_key).gene_outputs = gene_outputs;
    isr_model.(model_key).ypred_genes = gene_contributions( ...
        design_matrix,coefficients);
    isr_model.(model_key).ypred = design_matrix * coefficients;
    isr_model.(model_key) = apply_regression_metrics( ...
        isr_model.(model_key),partition.response, ...
        isr_model.(model_key).ypred,output_options);
    if strcmp(model_key,'train')
        training_design = design_matrix;
    end
end

if toolbox_statistics && size(coefficients,2) == 1 && ...
        isr.info.toolbox.stats() && ~isempty(training_design)
    stats = regstats(isr.userdata.ytrain,training_design(:,2:end));
    isr_model.train.pvals = stats.tstat.pval;
    isr_model.train.tbxStats = stats;
else
    isr_model.train.pvals = [];
    isr_model.train.tbxStats = [];
end

function dataset = stored_test_dataset(dataset,isr,resolved_model,coefficients)

try
    audit = isymreg_get_test_audit(isr,resolved_model);
catch exception
    dataset.rmse = Inf;
    dataset.warning = true;
    dataset.warningReason = exception.message;
    return
end
dataset.datapoints = size(audit.prediction,1);
if ~audit.available
    dataset.rmse = Inf;
    dataset.warning = true;
    dataset.warningReason = audit.message;
    return
end
dataset.gene_outputs = audit.gene_outputs;
dataset.ypred_genes = gene_contributions(audit.design_matrix,coefficients);
dataset.ypred = audit.prediction;
if isfield(audit,'full_metrics') && isstruct(audit.full_metrics) && ...
        ~isempty(fieldnames(audit.full_metrics))
    metrics = audit.full_metrics;
else
    metrics = audit.metrics;
end
dataset = apply_stored_metrics(dataset,metrics);

function dataset = apply_stored_metrics(dataset,metrics)

metric_names = {'r2','rmse','mse','sse','mae','maxe','err','r', ...
    'aggregate','per_output','output_count','output_names', ...
    'output_weights','output_scale'};
for metric_index = 1:numel(metric_names)
    metric_name = metric_names{metric_index};
    if isfield(metrics,metric_name)
        dataset.(metric_name) = metrics.(metric_name);
    end
end

function reason = missing_partition_reason(model_key,fallback)

if strcmp(model_key,'val')
    reason = 'No validation data was found.';
elseif strcmp(model_key,'test')
    reason = 'No test data was found.';
else
    reason = fallback;
end

function dataset = apply_regression_metrics(dataset,actual,predicted,output_options)

metrics = isymreg_regression_metrics(actual,predicted,output_options);
metric_names = {'r2','rmse','mse','sse','mae','maxe','err','r', ...
    'aggregate','per_output','output_count','output_names', ...
    'output_weights','output_scale'};

for metric_index = 1:numel(metric_names)
    metric_name = metric_names{metric_index};
    dataset.(metric_name) = metrics.(metric_name);
end

function contributions = gene_contributions(design_matrix,coefficients)

if size(coefficients,2) == 1
    contributions = design_matrix.*coefficients';
    return;
end
contributions = bsxfun(@times, ...
    reshape(design_matrix,size(design_matrix,1),size(design_matrix,2),1), ...
    reshape(coefficients,1,size(coefficients,1),size(coefficients,2)));
