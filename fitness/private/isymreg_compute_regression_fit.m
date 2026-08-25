function fit_result = isymreg_compute_regression_fit(evaluation_strings,isr,coefficients,evaluate_all)

if nargin < 3
    coefficients = [];
end
if nargin < 4 || isempty(evaluate_all)
    evaluate_all = false;
end

requested_partitions = {'train'};
if evaluate_all
    requested_partitions{end+1} = 'validation';
end
partitions = isymreg_dataset_partitions(isr,requested_partitions);
training = partitions(1);
if ~training.available
    error('ISYMREG:MissingTrainingData','%s',training.message);
end
output_options = isymreg_regression_output_options(isr,training.output_count);

[training_design,training_genes,evaluation_strings] = ...
    isymreg_evaluate_genes(isr,evaluation_strings,training.inputs, ...
    evaluator_context(isr,'train'));

if isempty(coefficients)
    regression_design = training_design;
    regression_response = training.response;
    if isr.userdata.bootSample
        sample_indices = isymreg_bootstrap_sample(training_design,isr.userdata.bootSampleSize);
        regression_design = training_design(sample_indices,:);
        regression_response = training.response(sample_indices,:);
    end
    coefficients = isymreg_fit_linear_coefficients(regression_design,regression_response, ...
        isr.fitness.regression.lambda);
end

if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end
if isvector(coefficients)
    coefficients = coefficients(:);
end
if ~isnumeric(coefficients) || ~ismatrix(coefficients) || ...
        size(coefficients,1) ~= size(training_design,2) || ...
        size(coefficients,2) ~= training.output_count || ...
        any(~isfinite(coefficients(:))) || ~isreal(coefficients)
    error('ISYMREG:InvalidRegressionCoefficients','The fitted gene coefficients are invalid.');
end

template = empty_partition_result;
partition_results = repmat(template,1,numel(partitions));
for partition_index = 1:numel(partitions)
    partition_results(partition_index).key = partitions(partition_index).key;
    partition_results(partition_index).model_key = partitions(partition_index).model_key;
    partition_results(partition_index).title = partitions(partition_index).title;
    if partition_index == 3
        if evaluate_all
            partition_results(partition_index) = stored_test_result( ...
                partition_results(partition_index),isr,evaluation_strings,coefficients);
        elseif ~partitions(partition_index).available
            partition_results(partition_index).message = partitions(partition_index).message;
        end
        continue;
    end
    if ~partitions(partition_index).available
        partition_results(partition_index).message = partitions(partition_index).message;
        continue;
    end
    if partition_index == 1
        design_matrix = training_design;
        gene_outputs = training_genes;
    elseif evaluate_all
        try
            [design_matrix,gene_outputs] = isymreg_evaluate_genes( ...
                isr,evaluation_strings,partitions(partition_index).inputs, ...
                evaluator_context(isr,partitions(partition_index).key));
        catch exception
            partition_results(partition_index).message = exception.message;
            continue;
        end
    else
        continue;
    end
    prediction = design_matrix*coefficients;
    partition_results(partition_index).available = true;
    partition_results(partition_index).response = partitions(partition_index).response;
    partition_results(partition_index).design_matrix = design_matrix;
    partition_results(partition_index).gene_outputs = gene_outputs;
    partition_results(partition_index).prediction = prediction;
    partition_results(partition_index).metrics = ...
        isymreg_regression_metrics(partitions(partition_index).response, ...
        prediction,output_options);
end

fit_result.valid = true;
fit_result.evaluation_strings = evaluation_strings;
fit_result.coefficients = coefficients;
fit_result.partitions = partition_results;
fit_result.output_count = output_options.output_count;
fit_result.output_names = output_options.output_names;
fit_result.output_weights = output_options.output_weights;
fit_result.output_scale = output_options.output_scale;
fit_result.training_fitness = partition_results(1).metrics.rmse;
fit_result.constraint_penalty = output_constraint_penalty( ...
    isr,partition_results(1).prediction,output_options);
fit_result.fitness = fit_result.training_fitness+fit_result.constraint_penalty;

end

function context = evaluator_context(isr,partition_key)

context = struct('partition',partition_key,'expression_format','decoded');
verified = isfield(isr,'state') && isstruct(isr.state) && ...
    isfield(isr.state,'evaluator_dataset_hashes_verified') && ...
    isr.state.evaluator_dataset_hashes_verified;
if verified && isfield(isr,'runcontrol') && ...
        isfield(isr.runcontrol,'cache') && isstruct(isr.runcontrol.cache) && ...
        isfield(isr.runcontrol.cache,'dataset_hashes') && ...
        isstruct(isr.runcontrol.cache.dataset_hashes) && ...
        isfield(isr.runcontrol.cache.dataset_hashes,partition_key)
    context.dataset_hash = ...
        isr.runcontrol.cache.dataset_hashes.(partition_key);
end

end

function result = stored_test_result(result,isr,evaluation_strings,coefficients)

selector = struct('evaluation_strings',{evaluation_strings}, ...
    'coefficients',coefficients);
try
    audit = isymreg_get_test_audit(isr,selector);
catch exception
    result.message = exception.message;
    return;
end
result.message = audit.message;
if ~audit.available
    return;
end
result.available = true;
result.design_matrix = audit.design_matrix;
result.gene_outputs = audit.gene_outputs;
result.prediction = audit.prediction;
if isfield(audit,'response')
    result.response = audit.response;
end
if isfield(audit,'full_metrics') && isstruct(audit.full_metrics) && ...
        ~isempty(fieldnames(audit.full_metrics))
    result.metrics = audit.full_metrics;
else
    result.metrics = audit.metrics;
end

end

function result = empty_partition_result

metrics = struct('r2',NaN,'rmse',NaN,'mse',NaN,'sse',NaN,'mae',NaN,'maxe',NaN,'err',[]);
result = struct('key','','model_key','','title','','available',false,'message','', ...
    'response',[],'design_matrix',[],'gene_outputs',[],'prediction',[],'metrics',metrics);

end

function penalty = output_constraint_penalty(isr,prediction,output_options)

penalty = 0;
if ~isfield(isr.fitness,'constraints') || ...
        ~isfield(isr.fitness.constraints,'penalty_weight') || ...
        isr.fitness.constraints.penalty_weight <= 0
    return;
end
bounds = isr.fitness.constraints.output_bounds;
bounds = normalize_output_bounds(bounds,size(prediction,2));
lower = bounds(:,1)';
upper = bounds(:,2)';
violations = max(lower-prediction,0)+max(prediction-upper,0);
scaled_violations = violations./output_options.output_scale;
per_output = sqrt(mean(scaled_violations.^2,1));
penalty = isr.fitness.constraints.penalty_weight*sqrt( ...
    sum(output_options.output_weights.*(per_output.^2)));

end

function bounds = normalize_output_bounds(bounds,output_count)

if ~isnumeric(bounds) || ~ismatrix(bounds) || ~isreal(bounds) || isempty(bounds)
    error('ISYMREG:InvalidOutputBounds','Output bounds must be a real numeric array.');
end
if isvector(bounds) && numel(bounds) == 2
    bounds = repmat(reshape(bounds,1,2),output_count,1);
elseif ~isequal(size(bounds),[output_count 2])
    error('ISYMREG:InvalidOutputBounds', ...
        'Output bounds must contain one lower and upper bound per output.');
end
if any(isnan(bounds(:))) || any(bounds(:,1) > bounds(:,2))
    error('ISYMREG:InvalidOutputBounds', ...
        'Every output lower bound must not exceed its upper bound.');
end

end
