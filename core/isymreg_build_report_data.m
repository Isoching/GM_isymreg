function [model,datasets,report,advanced] = isymreg_build_report_data(isr,selector,display_name,report_data)

if nargin < 4 || isempty(report_data)
    report_data = struct;
end

if isstruct(selector) && isfield(selector,'valid')
    model = selector;
else
    disp('Simplifying model ...');
    model = isymreg_model_to_struct(isr,selector);
end

if ~model.valid
    error('ISYMREG:InvalidReportModel','Cannot generate a report for this invalid model: %s',model.invalidReason);
end
if isfield(model,'numOutputs') && model.numOutputs ~= 1
    error('ISYMREG:MultiOutputReportUnsupported', ...
        'The enhanced HTML validation report currently supports single-output models only.');
end

datasets = build_dataset_summary(isr,model);
report = build_report_summary(isr,model,selector,datasets,display_name);
advanced = build_advanced_diagnostics(isr,model,datasets,report_data);

end

function datasets = build_dataset_summary(isr,model)

partitions = isymreg_dataset_partitions(isr,{'train','validation'});
colors = {'#2563eb','#7c3aed','#ea580c'};
empty_metrics = struct('r2',NaN,'rmse',NaN,'mae',NaN,'maxe',NaN,'mse',NaN,'sse',NaN);
template = struct('key','','title','','color','','available',false,'warning','','count',0, ...
    'actual_model',[],'predicted_model',[],'actual_raw',[],'predicted_raw',[], ...
    'model_metrics',empty_metrics,'raw_metrics',empty_metrics);
datasets = repmat(template,1,numel(partitions));
has_scaler = isfield(isr.userdata,'scaler') && isfield(isr.userdata.scaler,'columns') && ...
    isfield(isr.userdata.scaler,'scale') && isfield(isr.userdata.scaler,'offset');

for index = 1:numel(partitions)
    partition = partitions(index);
    datasets(index).key = partition.model_key;
    datasets(index).title = partition.title;
    datasets(index).color = colors{index};
    model_data = model.(partition.model_key);
    if strcmp(partition.model_key,'test')
        [partition_available,actual_model,predicted_model,partition_message,partition_scaler] = ...
            stored_test_pair(isr,model);
    else
        partition_scaler = struct;
        if isfield(model_data,'warning') && model_data.warning
            datasets(index).warning = model_data.warningReason;
            continue;
        end
        partition_available = partition.available;
        actual_model = partition.response;
        predicted_model = [];
        if isfield(model_data,'ypred')
            predicted_model = model_data.ypred;
        end
        partition_message = partition.message;
    end
    if ~partition_available || isempty(predicted_model)
        datasets(index).warning = partition_message;
        if isempty(datasets(index).warning)
            datasets(index).warning = ['No ' lower(partition.title) ' predictions are available.'];
        end
        continue;
    end
    predicted_model = predicted_model(:);
    if numel(actual_model) ~= numel(predicted_model) || any(~isfinite(actual_model)) || any(~isfinite(predicted_model))
        datasets(index).warning = ['The ' lower(partition.title) ' predictions are incomplete or non-finite.'];
        continue;
    end
    datasets(index).available = true;
    datasets(index).count = numel(actual_model);
    datasets(index).actual_model = actual_model;
    datasets(index).predicted_model = predicted_model;
    datasets(index).model_metrics = isymreg_regression_metrics(actual_model,predicted_model);
    if valid_report_scaler(partition_scaler)
        response_column = partition_scaler.columns;
        datasets(index).actual_raw = isymreg_inverse_scaler( ...
            actual_model,partition_scaler,response_column);
        datasets(index).predicted_raw = isymreg_inverse_scaler( ...
            predicted_model,partition_scaler,response_column);
    elseif has_scaler
        response_column = isr.userdata.scaler.columns;
        datasets(index).actual_raw = isymreg_inverse_scaler( ...
            actual_model,isr.userdata.scaler,response_column);
        datasets(index).predicted_raw = isymreg_inverse_scaler( ...
            predicted_model,isr.userdata.scaler,response_column);
    else
        datasets(index).actual_raw = actual_model;
        datasets(index).predicted_raw = predicted_model;
    end
    datasets(index).raw_metrics = isymreg_regression_metrics(datasets(index).actual_raw,datasets(index).predicted_raw);
end

end

function [available,response,prediction,message,scaler] = stored_test_pair(isr,model)

available = false;
response = [];
prediction = [];
scaler = struct;
try
    audit = isymreg_get_test_audit(isr,model);
catch exception
    message = exception.message;
    return;
end
message = audit.message;
if ~audit.available || ~isfield(audit,'response') || ...
        ~isfield(audit,'prediction') || isempty(audit.response) || ...
        isempty(audit.prediction) || ...
        ~isequal(size(audit.response),size(audit.prediction)) || ...
        any(~isfinite(audit.response(:))) || ...
        any(~isfinite(audit.prediction(:))) || ...
        ~isreal(audit.response) || ~isreal(audit.prediction)
    if isempty(message)
        message = 'The stored test audit does not contain a complete finite prediction pair.';
    end
    return;
end
available = true;
response = audit.response;
prediction = audit.prediction;
if isfield(audit,'scaler') && valid_report_scaler(audit.scaler)
    scaler = audit.scaler;
end

end

function report = build_report_summary(isr,model,selector,datasets,display_name)

report.display_name = display_name;
report.dataset_name = isymreg_report_field_text(isr.userdata,'name','Unspecified dataset');
report.output_name = isymreg_report_field_text(isr.nodes.output,'name','Response');
report.selector = selector_text(selector,isr);
report.generated = datestr(now,'dd-mmm-yyyy HH:MM:SS');
report.primary_index = find([datasets.available],1,'last');
if isempty(report.primary_index)
    report.primary_index = 1;
end
primary = datasets(report.primary_index);
if primary.available && primary.count >= 5 && all(isfinite([primary.raw_metrics.rmse primary.model_metrics.rmse]))
    report.status = 'Completed';
    report.status_class = 'status-good';
elseif primary.available && all(isfinite([primary.raw_metrics.rmse primary.model_metrics.rmse]))
    report.status = 'Limited sample';
    report.status_class = 'status-warn';
else
    report.status = 'Review required';
    report.status_class = 'status-warn';
end
report.primary_title = primary.title;
report.primary_r2 = primary.raw_metrics.r2;
report.primary_raw_rmse = primary.raw_metrics.rmse;
report.primary_model_rmse = primary.model_metrics.rmse;
report.generalization_gap = NaN;
if datasets(1).available && primary.available
    report.generalization_gap = primary.raw_metrics.rmse - datasets(1).raw_metrics.rmse;
end
report.summary = executive_summary(model,primary,report.generalization_gap);
report.scaled = has_response_scaler(isr);
report.response_scale = 1;
report.response_offset = 0;
if report.scaled
    response_column = isr.userdata.scaler.columns;
    report.response_scale = isr.userdata.scaler.scale(response_column);
    report.response_offset = isr.userdata.scaler.offset(response_column);
end

end

function text_value = selector_text(selector,isr)

if isnumeric(selector) && isscalar(selector)
    text_value = ['Population model ' int2str(selector)];
elseif ischar(selector)
    if strcmpi(selector,'best')
        text_value = 'Best model on training data';
    elseif strcmpi(selector,'valbest')
        text_value = 'Best model on validation data';
    elseif strcmpi(selector,'testbest')
        text_value = 'Best model on test data';
    else
        text_value = selector;
    end
elseif isstring(selector) && isscalar(selector)
    text_value = selector_text(char(selector),isr);
elseif isstruct(selector)
    text_value = 'User-supplied model structure';
else
    text_value = 'Selected symbolic model';
end
if isfield(isr.info,'merged') && isr.info.merged
    text_value = [text_value ' from merged runs'];
end

end

function summary = executive_summary(model,primary,gap)

if ~primary.available
    summary = 'The symbolic model was generated, but no complete evaluation partition is available for the headline assessment.';
    return;
end
summary = sprintf(['The selected model achieves %s R² of %s and original-scale RMSE of %s. ' ...
    'It contains %d genes, %d nodes, and has maximum depth %d.'],lower(primary.title), ...
    isymreg_report_format_number(primary.raw_metrics.r2),isymreg_report_format_number(primary.raw_metrics.rmse), ...
    model.genes.num_genes,model.numNodes,model.maxDepth);
if primary.count < 5
    summary = [summary sprintf(' The %s partition contains only %d observations, so repeated cross-validation is recommended before deployment.',lower(primary.title),primary.count)];
elseif isfinite(gap) && gap > 0
    summary = [summary sprintf(' Its original-scale RMSE is %s higher than the training RMSE.',isymreg_report_format_number(gap))];
end

end

function value = has_response_scaler(isr)

value = isfield(isr,'userdata') && isstruct(isr.userdata) && ...
    isfield(isr.userdata,'scaler') && valid_report_scaler(isr.userdata.scaler);

end

function value = valid_report_scaler(scaler)

value = isstruct(scaler) && isscalar(scaler) && ...
    isfield(scaler,'columns') && isnumeric(scaler.columns) && ...
    isscalar(scaler.columns) && isreal(scaler.columns) && ...
    isfinite(scaler.columns) && scaler.columns >= 1 && ...
    mod(scaler.columns,1) == 0 && ...
    isfield(scaler,'scale') && isnumeric(scaler.scale) && ...
    isfield(scaler,'offset') && isnumeric(scaler.offset) && ...
    numel(scaler.scale) >= scaler.columns && ...
    numel(scaler.offset) >= scaler.columns && ...
    all(isfinite(scaler.scale(1:scaler.columns))) && ...
    all(isfinite(scaler.offset(1:scaler.columns))) && ...
    all(scaler.scale(1:scaler.columns) ~= 0);

end

function advanced = build_advanced_diagnostics(isr,model,datasets,report_data)

resolved_model = isymreg_resolve_model(isr,model);
advanced.residuals = build_residual_diagnostics(datasets);
advanced.cross_validation = extract_cross_validation(report_data);
advanced.uncertainty = extract_uncertainty(isr,report_data);
advanced.extrapolation = build_extrapolation_diagnostics(isr,report_data);
advanced.constraints = build_constraint_diagnostics(isr,datasets);
advanced.pareto = build_pareto_diagnostics(isr,model);
advanced.raw_data = build_raw_data(isr,model);
advanced.sensitivity = build_sensitivity_analysis(isr,resolved_model);
advanced.gene_contribution = build_gene_contribution_analysis( ...
    isr,model,resolved_model);
advanced.comparison = build_model_comparison(isr,model,datasets,report_data);
advanced.conclusions = build_automatic_conclusions(model,datasets,advanced);

end

function residuals = build_residual_diagnostics(datasets)

residuals.available = false;
residuals.count = 0;
residuals.mean = NaN;
residuals.std = NaN;
residuals.median = NaN;
residuals.lag_one = NaN;
residuals.by_partition = repmat(struct('available',false,'title','','mean',NaN,'std',NaN,'median',NaN,'count',0),1,numel(datasets));
partition_values = cell(1,numel(datasets));
for index = 1:numel(datasets)
    residuals.by_partition(index).title = datasets(index).title;
    if ~datasets(index).available
        continue;
    end
    values = datasets(index).actual_raw-datasets(index).predicted_raw;
    residuals.by_partition(index).available = true;
    residuals.by_partition(index).count = numel(values);
    residuals.by_partition(index).mean = mean(values);
    residuals.by_partition(index).std = std(values);
    residuals.by_partition(index).median = median(values);
    partition_values{index} = values(:);
end
combined = vertcat(partition_values{:});
if isempty(combined)
    return;
end
residuals.available = true;
residuals.count = numel(combined);
residuals.mean = mean(combined);
residuals.std = std(combined);
residuals.median = median(combined);
if numel(combined) > 2 && std(combined(1:end-1)) > 0 && std(combined(2:end)) > 0
    correlation = corrcoef(combined(1:end-1),combined(2:end));
    residuals.lag_one = correlation(1,2);
end

end

function cross_validation = extract_cross_validation(report_data)

cross_validation.available = false;
cross_validation.message = 'No repeated cross-validation result was supplied. Pass report_data.cross_validation from isymreg_cross_validate to populate this panel.';
cross_validation.metrics = table;
cross_validation.summary = struct;
cross_validation.options = struct;
if ~isfield(report_data,'cross_validation') || ~isstruct(report_data.cross_validation)
    return;
end
candidate = report_data.cross_validation;
if ~isfield(candidate,'source') || ~strcmp(candidate.source,'isymreg_cross_validate') || ...
        ~isfield(candidate,'metrics') || ~istable(candidate.metrics)
    cross_validation.message = 'The supplied cross-validation structure is not a valid isymreg_cross_validate result.';
    return;
end
required = {'Repeat','Fold','Seed','TrainRMSE','ValidationRMSE','TestRMSE','TestR2'};
if ~all(ismember(required,candidate.metrics.Properties.VariableNames))
    cross_validation.message = 'The supplied cross-validation metrics table is incomplete.';
    return;
end
cross_validation.available = true;
cross_validation.metrics = candidate.metrics;
cross_validation.summary = candidate.summary;
cross_validation.options = candidate.options;
cross_validation.message = '';

end

function uncertainty = extract_uncertainty(isr,report_data)

uncertainty.available = false;
uncertainty.message = 'No ensemble uncertainty result was supplied. Pass report_data.ensemble from isymreg_train_ensemble to calculate empirical prediction intervals.';
uncertainty.confidence = NaN;
uncertainty.input_data = [];
uncertainty.mean = [];
uncertainty.lower = [];
uncertainty.upper = [];
uncertainty.standard_deviation = [];
uncertainty.member_count = 0;
if ~isfield(report_data,'ensemble') || ~isstruct(report_data.ensemble)
    return;
end
ensemble = report_data.ensemble;
if ~isfield(ensemble,'source') || ~strcmp(ensemble.source,'isymreg_train_ensemble') || ...
        ~isfield(ensemble,'members') || isempty(ensemble.members)
    uncertainty.message = 'The supplied ensemble structure is not a valid isymreg_train_ensemble result.';
    return;
end
confidence = 0.95;
if isfield(report_data,'uncertainty_confidence') && isnumeric(report_data.uncertainty_confidence) && ...
        isscalar(report_data.uncertainty_confidence) && report_data.uncertainty_confidence > 0 && report_data.uncertainty_confidence < 1
    confidence = report_data.uncertainty_confidence;
end
if isfield(report_data,'uncertainty_inputs') && isnumeric(report_data.uncertainty_inputs) && ...
        size(report_data.uncertainty_inputs,2) == isr.nodes.inputs.num_inp
    input_data = report_data.uncertainty_inputs;
else
    training_values = development_raw_values(isr,false);
    if isempty(training_values)
        uncertainty.message = 'The ensemble is available, but no original-scale training inputs were found.';
        return;
    end
    input_data = training_values(:,1:end-1);
end
try
    prediction = isymreg_predict_ensemble(ensemble,input_data,confidence);
catch caught
    uncertainty.message = ['Uncertainty calculation failed: ' caught.message];
    return;
end
uncertainty.available = true;
uncertainty.message = '';
uncertainty.confidence = prediction.confidence;
uncertainty.input_data = input_data;
uncertainty.mean = prediction.mean;
uncertainty.lower = prediction.lower;
uncertainty.upper = prediction.upper;
uncertainty.standard_deviation = prediction.standard_deviation;
uncertainty.member_count = size(prediction.member_predictions,2);

end

function extrapolation = build_extrapolation_diagnostics(isr,report_data)

extrapolation.available = false;
extrapolation.message = 'Original-scale training inputs are unavailable.';
extrapolation.names = {};
extrapolation.train_min = [];
extrapolation.train_max = [];
extrapolation.audit_min = [];
extrapolation.audit_max = [];
extrapolation.outside_count = [];
extrapolation.outside_rows = [];
extrapolation.audit_data = [];
extrapolation.training_data = [];
training_values = development_raw_values(isr,false);
if isempty(training_values)
    return;
end
input_count = size(training_values,2)-1;
training = training_values(:,1:input_count);
if isfield(report_data,'extrapolation_inputs') && isnumeric(report_data.extrapolation_inputs) && ...
        size(report_data.extrapolation_inputs,2) == input_count
    audit_data = report_data.extrapolation_inputs;
else
    development_values = development_raw_values(isr,true);
    audit_data = development_values(:,1:input_count);
end
train_min = min(training,[],1);
train_max = max(training,[],1);
outside = audit_data < train_min | audit_data > train_max;
extrapolation.available = true;
extrapolation.message = '';
extrapolation.names = isr.nodes.inputs.names(1:input_count);
extrapolation.train_min = train_min;
extrapolation.train_max = train_max;
extrapolation.audit_min = min(audit_data,[],1);
extrapolation.audit_max = max(audit_data,[],1);
extrapolation.outside_count = sum(outside,1);
extrapolation.outside_rows = find(any(outside,2));
extrapolation.audit_data = audit_data;
extrapolation.training_data = training;

end

function constraints = build_constraint_diagnostics(isr,datasets)

constraints.available = false;
constraints.message = 'No physical output bounds are configured.';
constraints.lower = -Inf;
constraints.upper = Inf;
constraints.penalty_weight = 0;
constraints.count = 0;
constraints.total = 0;
constraints.min_prediction = NaN;
constraints.max_prediction = NaN;
if ~isfield(isr.fitness,'constraints') || ~isfield(isr.fitness.constraints,'output_bounds')
    return;
end
bounds = isr.fitness.constraints.output_bounds(:)';
if numel(bounds) ~= 2
    return;
end
if has_response_scaler(isr)
    response_column = isr.userdata.scaler.columns;
    bounds = bounds .* isr.userdata.scaler.scale(response_column) + isr.userdata.scaler.offset(response_column);
end
partition_predictions = cell(1,numel(datasets));
for index = 1:numel(datasets)
    if datasets(index).available
        partition_predictions{index} = datasets(index).predicted_raw(:);
    end
end
predictions = vertcat(partition_predictions{:});
constraints.available = true;
constraints.message = '';
constraints.lower = bounds(1);
constraints.upper = bounds(2);
constraints.penalty_weight = isymreg_report_numeric_field_value(isr.fitness.constraints,'penalty_weight',0);
constraints.total = numel(predictions);
if ~isempty(predictions)
    violations = predictions < constraints.lower | predictions > constraints.upper;
    constraints.count = sum(violations);
    constraints.min_prediction = min(predictions);
    constraints.max_prediction = max(predictions);
end

end

function pareto = build_pareto_diagnostics(isr,model)

pareto.available = false;
pareto.message = 'Final-population R² and complexity values are unavailable.';
pareto.r2 = [];
pareto.complexity = [];
pareto.front = [];
pareto.selected_index = [];
if ~isfield(isr.fitness,'r2train') || ~isfield(isr.fitness,'complexity')
    return;
end
r2 = isr.fitness.r2train(:);
complexity = isr.fitness.complexity(:);
valid = isfinite(r2) & isfinite(complexity) & r2 >= 0;
if ~any(valid)
    return;
end
population_indices = find(valid);
r2 = r2(valid);
complexity = complexity(valid);
pareto_mask = isymreg_pareto_rank_one([1-r2 complexity]);
selected_index = find_selected_population_model(isr,model);
pareto.available = true;
pareto.message = '';
pareto.r2 = r2;
pareto.complexity = complexity;
pareto.population_indices = population_indices;
pareto.front = logical(pareto_mask(:));
pareto.selected_index = selected_index;

end

function selected_index = find_selected_population_model(isr,model)

selected_index = [];
target_genes = model.genes.geneStrs;
for index = 1:numel(isr.pop)
    candidate = isr.pop{index};
    if numel(candidate) == numel(target_genes) && all(cellfun(@strcmp,candidate,target_genes))
        selected_index = index;
        return;
    end
end

end

function raw = build_raw_data(isr,model)

raw.available = false;
raw.message = 'No signature-authorised original-scale partition data are available.';
raw.values = [];
raw.names = {};
raw.partitions = {};
partitions = isymreg_dataset_partitions(isr,{'train','validation'});
for partition_index = 1:2
    partition = partitions(partition_index);
    if ~partition.available
        continue;
    end
    values = model_values_to_raw(isr,partition.inputs,partition.response);
    raw.values = [raw.values;values];
    raw.partitions = [raw.partitions;repmat({partition.title},size(values,1),1)];
end
try
    audit = isymreg_get_test_audit(isr,model);
catch
    audit = struct('available',false);
end
if isfield(audit,'available') && audit.available && ...
        isfield(audit,'inputs') && isfield(audit,'response') && ...
        isnumeric(audit.inputs) && isnumeric(audit.response) && ...
        size(audit.inputs,1) == size(audit.response,1) && ...
        ~isempty(audit.inputs) && ~isempty(audit.response) && ...
        all(isfinite(audit.inputs(:))) && all(isfinite(audit.response(:))) && ...
        isreal(audit.inputs) && isreal(audit.response)
    try
        audit_scaler = struct;
        if isfield(audit,'scaler') && valid_report_scaler(audit.scaler)
            audit_scaler = audit.scaler;
        end
        test_values = model_values_to_raw( ...
            isr,audit.inputs,audit.response,audit_scaler);
    catch
        test_values = [];
    end
    if ~isempty(test_values) && ...
            (isempty(raw.values) || size(test_values,2) == size(raw.values,2))
        raw.values = [raw.values;test_values];
        raw.partitions = [raw.partitions;repmat({'Test'},size(test_values,1),1)];
    end
end
if isempty(raw.values)
    return;
end
input_count = size(raw.values,2)-1;
raw.names = isr.nodes.inputs.names(1:min(input_count,numel(isr.nodes.inputs.names)));
for index = numel(raw.names)+1:input_count
    raw.names{index} = ['x' int2str(index)];
end
raw.names{input_count+1} = isymreg_report_field_text(isr.nodes.output,'name','Response');
raw.available = true;
raw.message = '';

end

function sensitivity = build_sensitivity_analysis(isr,resolved_model)

sensitivity.available = false;
sensitivity.message = 'Original-scale training inputs are unavailable.';
sensitivity.names = {};
sensitivity.mean_absolute_effect = [];
sensitivity.signed_effect = [];
sensitivity.relative_percent = [];
sensitivity.direction = {};
sensitivity.sample_count = 0;
sensitivity.output_range = NaN;
training_values = development_raw_values(isr,false);
if isempty(training_values)
    return;
end
input_count = size(training_values,2)-1;
if input_count < 1
    return;
end
training_inputs = training_values(:,1:input_count);
training_output = training_values(:,end);
lower_bounds = min(training_inputs,[],1);
upper_bounds = max(training_inputs,[],1);
input_span = upper_bounds-lower_bounds;
output_range = max(training_output)-min(training_output);
if ~isfinite(output_range) || output_range <= 0
    output_range = max(std(training_output),1);
end
mean_absolute_effect = zeros(1,input_count);
signed_effect = zeros(1,input_count);
direction = repmat({'Flat'},1,input_count);
try
    for input_index = 1:input_count
        if input_span(input_index) <= 0
            continue;
        end
        delta = max(input_span(input_index)*1e-3,eps(max(1,max(abs(training_inputs(:,input_index))))));
        upper_inputs = training_inputs;
        lower_inputs = training_inputs;
        upper_inputs(:,input_index) = min(upper_bounds(input_index),training_inputs(:,input_index)+delta);
        lower_inputs(:,input_index) = max(lower_bounds(input_index),training_inputs(:,input_index)-delta);
        denominator = upper_inputs(:,input_index)-lower_inputs(:,input_index);
        valid = denominator > 0;
        if ~any(valid)
            continue;
        end
        upper_prediction = evaluate_report_model(isr,resolved_model,upper_inputs);
        lower_prediction = evaluate_report_model(isr,resolved_model,lower_inputs);
        derivative = (upper_prediction(valid)-lower_prediction(valid))./denominator(valid);
        mean_absolute_effect(input_index) = mean(abs(derivative))*input_span(input_index)/output_range;
        signed_effect(input_index) = mean(derivative)*input_span(input_index)/output_range;
        if mean_absolute_effect(input_index) <= 1e-12
            direction{input_index} = 'Flat';
        elseif signed_effect(input_index)/mean_absolute_effect(input_index) > 0.25
            direction{input_index} = 'Increasing';
        elseif signed_effect(input_index)/mean_absolute_effect(input_index) < -0.25
            direction{input_index} = 'Decreasing';
        else
            direction{input_index} = 'Mixed';
        end
    end
catch caught
    sensitivity.message = ['Sensitivity evaluation failed: ' caught.message];
    return;
end
relative_percent = zeros(size(mean_absolute_effect));
effect_sum = sum(mean_absolute_effect);
if effect_sum > 0
    relative_percent = 100*mean_absolute_effect/effect_sum;
end
names = isr.nodes.inputs.names(1:min(input_count,numel(isr.nodes.inputs.names)));
for input_index = numel(names)+1:input_count
    names{input_index} = ['x' int2str(input_index)];
end
sensitivity.available = true;
sensitivity.message = '';
sensitivity.names = names;
sensitivity.mean_absolute_effect = mean_absolute_effect;
sensitivity.signed_effect = signed_effect;
sensitivity.relative_percent = relative_percent;
sensitivity.direction = direction;
sensitivity.sample_count = size(training_inputs,1);
sensitivity.output_range = output_range;

end

function contribution = build_gene_contribution_analysis(isr,model,resolved_model)

contribution.available = false;
contribution.message = 'Original-scale inputs are unavailable for gene contribution analysis.';
contribution.labels = {};
contribution.expressions = {};
contribution.mean_absolute = [];
contribution.mean_signed = [];
contribution.standard_deviation = [];
contribution.minimum = [];
contribution.maximum = [];
contribution.relative_percent = [];
contribution.bias = NaN;
contribution.sample_count = 0;
training_values = development_raw_values(isr,false);
if isempty(training_values)
    return;
end
input_count = size(training_values,2)-1;
try
    [~,components] = evaluate_report_model( ...
        isr,resolved_model,training_values(:,1:input_count));
catch caught
    contribution.message = ['Gene contribution evaluation failed: ' caught.message];
    return;
end
if size(components,2) ~= model.genes.num_genes+1
    contribution.message = 'The evaluated contribution matrix does not match the selected model.';
    return;
end
gene_components = components(:,2:end);
mean_absolute = mean(abs(gene_components),1);
relative_percent = zeros(size(mean_absolute));
contribution_sum = sum(mean_absolute);
if contribution_sum > 0
    relative_percent = 100*mean_absolute/contribution_sum;
end
labels = cell(1,model.genes.num_genes);
for gene_index = 1:model.genes.num_genes
    labels{gene_index} = ['Gene ' int2str(gene_index)];
end
contribution.available = true;
contribution.message = '';
contribution.labels = labels;
contribution.expressions = model.genes.geneStrs;
contribution.mean_absolute = mean_absolute;
contribution.mean_signed = mean(gene_components,1);
contribution.standard_deviation = std(gene_components,0,1);
contribution.minimum = min(gene_components,[],1);
contribution.maximum = max(gene_components,[],1);
contribution.relative_percent = relative_percent;
contribution.bias = mean(components(:,1));
contribution.sample_count = size(components,1);

end

function comparison = build_model_comparison(isr,model,datasets,report_data)

comparison.available = false;
comparison.message = 'Only the current selected model is available. Supply report_data.ensemble or report_data.comparison_models to compare multiple surrogate models.';
comparison.rows = comparison_row('Current selected model',isr,model,datasets);
comparison.best_index = 1;
comparison.skipped = {};
if isfield(report_data,'ensemble') && isstruct(report_data.ensemble) && ...
        isfield(report_data.ensemble,'members') && ~isempty(report_data.ensemble.members)
    ensemble = report_data.ensemble;
    for member_index = 1:numel(ensemble.members)
        try
            member_isr = ensemble.members{member_index};
            member_selector = default_model_selector(member_isr);
            if isfield(ensemble,'selectors') && numel(ensemble.selectors) >= member_index
                if iscell(ensemble.selectors)
                    member_selector = ensemble.selectors{member_index};
                else
                    member_selector = ensemble.selectors(member_index);
                end
            end
            member_model = isymreg_model_to_struct(member_isr,member_selector,false,false,true);
            if ~member_model.valid
                error('ISYMREG:InvalidComparisonModel','%s',member_model.invalidReason);
            end
            member_datasets = build_dataset_summary(member_isr,member_model);
            if isfield(ensemble,'seeds') && numel(ensemble.seeds) >= member_index
                member_name = ['Ensemble seed ' isymreg_report_format_number(ensemble.seeds(member_index))];
            else
                member_name = ['Ensemble member ' int2str(member_index)];
            end
            comparison.rows(end+1) = comparison_row(member_name,member_isr,member_model,member_datasets);
        catch caught
            comparison.skipped{end+1} = ['Ensemble member ' int2str(member_index) ': ' caught.message];
        end
    end
end
if isfield(report_data,'comparison_models') && ~isempty(report_data.comparison_models)
    candidates = report_data.comparison_models;
    if isstruct(candidates)
        candidates = num2cell(candidates);
    end
    if iscell(candidates)
        for candidate_index = 1:numel(candidates)
            try
                candidate = candidates{candidate_index};
                if ~isstruct(candidate) || ~isfield(candidate,'isr')
                    error('ISYMREG:InvalidComparisonEntry','Each comparison entry must contain an isr field.');
                end
                candidate_isr = candidate.isr;
                candidate_selector = default_model_selector(candidate_isr);
                if isfield(candidate,'selector') && ~isempty(candidate.selector)
                    candidate_selector = candidate.selector;
                end
                candidate_name = ['Comparison model ' int2str(candidate_index)];
                if isfield(candidate,'name')
                    candidate_name = isymreg_report_field_text(candidate,'name',candidate_name);
                end
                candidate_model = isymreg_model_to_struct(candidate_isr,candidate_selector,false,false,true);
                if ~candidate_model.valid
                    error('ISYMREG:InvalidComparisonModel','%s',candidate_model.invalidReason);
                end
                candidate_datasets = build_dataset_summary(candidate_isr,candidate_model);
                comparison.rows(end+1) = comparison_row(candidate_name,candidate_isr,candidate_model,candidate_datasets);
            catch caught
                comparison.skipped{end+1} = ['Comparison model ' int2str(candidate_index) ': ' caught.message];
            end
        end
    else
        comparison.skipped{end+1} = 'comparison_models must be a structure array or cell array of structures.';
    end
end
if isfield(report_data,'external_comparison') && ~isempty(report_data.external_comparison)
    external_rows = report_data.external_comparison;
    if isstruct(external_rows)
        for external_index = 1:numel(external_rows)
            try
                comparison.rows(end+1) = external_comparison_row(external_rows(external_index),comparison.rows(1));
            catch caught
                comparison.skipped{end+1} = ['External comparison ' int2str(external_index) ': ' caught.message];
            end
        end
    else
        comparison.skipped{end+1} = 'external_comparison must be a structure array.';
    end
end
if numel(comparison.rows) > 1
    comparison.available = true;
    comparison.message = '';
end
normalised_rmse = [comparison.rows.normalised_rmse];
valid = find(isfinite(normalised_rmse));
if ~isempty(valid)
    [~,local_index] = min(normalised_rmse(valid));
    comparison.best_index = valid(local_index);
end

end

function row = comparison_row(name,isr,model,datasets)

primary_index = find([datasets.available],1,'last');
if isempty(primary_index)
    primary_index = 1;
end
primary = datasets(primary_index);
row.name = name;
row.engine = 'ISYMREG';
row.status = 'Measured';
row.dataset = isymreg_report_field_text(isr.userdata,'name','Unspecified dataset');
row.response = isymreg_report_field_text(isr.nodes.output,'name','Response');
row.partition = primary.title;
row.sample_count = primary.count;
row.r2 = primary.raw_metrics.r2;
row.original_rmse = primary.raw_metrics.rmse;
row.model_scale_rmse = primary.model_metrics.rmse;
row.response_range = comparison_response_range(isr);
row.normalised_rmse = NaN;
if isfinite(row.original_rmse) && isfinite(row.response_range) && row.response_range > 0
    row.normalised_rmse = row.original_rmse/row.response_range;
end
row.original_mae = primary.raw_metrics.mae;
row.genes = model.genes.num_genes;
row.nodes = model.numNodes;
row.complexity = model.expComplexity;

end

function row = external_comparison_row(source,template)

row = template;
row.name = isymreg_report_field_text(source,'name','External symbolic-regression model');
row.engine = isymreg_report_field_text(source,'engine','External');
row.status = isymreg_report_field_text(source,'status','Measured externally');
text_fields = {'dataset','response','partition'};
for field_index = 1:numel(text_fields)
    field_name = text_fields{field_index};
    if isfield(source,field_name)
        row.(field_name) = isymreg_report_field_text(source,field_name,row.(field_name));
    end
end
numeric_fields = {'sample_count','r2','original_rmse','normalised_rmse', ...
    'model_scale_rmse','response_range','original_mae','genes','nodes','complexity'};
for field_index = 1:numel(numeric_fields)
    field_name = numeric_fields{field_index};
    row.(field_name) = NaN;
    if isfield(source,field_name) && isnumeric(source.(field_name)) && ...
            isscalar(source.(field_name)) && isreal(source.(field_name))
        row.(field_name) = source.(field_name);
    end
end

end

function value = comparison_response_range(isr)

value = NaN;
training_values = development_raw_values(isr,false);
if isempty(training_values)
    return;
end
response = training_values(:,end);
value = max(response)-min(response);

end

function selector = default_model_selector(isr)

if isfield(isr.results,'selected')
    selector = 'selected';
elseif isfield(isr.results,'valbest')
    selector = 'valbest';
else
    selector = 'best';
end

end

function conclusions = build_automatic_conclusions(model,datasets,advanced)

conclusions.items = struct('level',{},'title',{},'text',{});
primary_index = find([datasets.available],1,'last');
if ~isempty(primary_index)
    primary = datasets(primary_index);
    conclusions.items(end+1) = conclusion_item('result','Predictive performance',sprintf( ...
        '%s performance is R² %s with original-scale RMSE %s across %d observations.', ...
        primary.title,isymreg_report_format_number(primary.raw_metrics.r2),isymreg_report_format_number(primary.raw_metrics.rmse),primary.count));
    if primary.count < 5
        conclusions.items(end+1) = conclusion_item('attention','Sample-size caution',sprintf( ...
            'The headline %s partition contains only %d observations, so the reported hold-out result has high sampling uncertainty.',lower(primary.title),primary.count));
    end
end
if advanced.cross_validation.available
    conclusions.items(end+1) = conclusion_item('evidence','Cross-validation evidence',sprintf( ...
        'Repeated folds give mean test RMSE %s ± %s and mean test R² %s.', ...
        isymreg_report_format_number(advanced.cross_validation.summary.mean_test_rmse), ...
        isymreg_report_format_number(advanced.cross_validation.summary.std_test_rmse), ...
        isymreg_report_format_number(advanced.cross_validation.summary.mean_test_r2)));
end
if advanced.sensitivity.available && any(isfinite(advanced.sensitivity.relative_percent))
    [top_share,top_index] = max(advanced.sensitivity.relative_percent);
    conclusions.items(end+1) = conclusion_item('evidence','Most influential input',sprintf( ...
        '%s ranks first in the local finite-difference sensitivity analysis with %s%% of the total standardised effect and a %s aggregate direction.', ...
        advanced.sensitivity.names{top_index},isymreg_report_format_number(top_share),lower(advanced.sensitivity.direction{top_index})));
end
if advanced.gene_contribution.available && any(isfinite(advanced.gene_contribution.relative_percent))
    [top_share,top_index] = max(advanced.gene_contribution.relative_percent);
    conclusions.items(end+1) = conclusion_item('evidence','Dominant symbolic term',sprintf( ...
        'Gene %d contributes %s%% of total mean absolute gene activity over the original-scale training data.',top_index,isymreg_report_format_number(top_share)));
end
if advanced.uncertainty.available
    interval_width = advanced.uncertainty.upper-advanced.uncertainty.lower;
    conclusions.items(end+1) = conclusion_item('context','Ensemble spread',sprintf( ...
        '%d ensemble members produce a %.1f%% empirical interval with mean width %s.', ...
        advanced.uncertainty.member_count,100*advanced.uncertainty.confidence,isymreg_report_format_number(mean(interval_width))));
end
if advanced.extrapolation.available
    outside_count = numel(advanced.extrapolation.outside_rows);
    if outside_count > 0
        conclusions.items(end+1) = conclusion_item('attention','Applicability-domain warning',sprintf( ...
            '%d of %d audited rows lie outside at least one training-input range and should be treated as extrapolation.', ...
            outside_count,size(advanced.extrapolation.audit_data,1)));
    else
        conclusions.items(end+1) = conclusion_item('result','Applicability domain','All audited rows lie within the axis-aligned input ranges observed during training.');
    end
end
if advanced.constraints.available
    if advanced.constraints.count == 0
        conclusions.items(end+1) = conclusion_item('result','Physical bounds','All stored partition predictions satisfy the configured output bounds.');
    else
        conclusions.items(end+1) = conclusion_item('attention','Physical-bound violations',sprintf( ...
            '%d of %d stored predictions violate the configured output bounds.',advanced.constraints.count,advanced.constraints.total));
    end
end
if advanced.comparison.available
    best = advanced.comparison.rows(advanced.comparison.best_index);
    conclusions.items(end+1) = conclusion_item('evidence','Model comparison',sprintf( ...
        '%s has the lowest training-range-normalised headline RMSE (%s) among %d compared surrogate models.', ...
        best.name,isymreg_report_format_number(best.normalised_rmse),numel(advanced.comparison.rows)));
end
if isempty(conclusions.items)
    conclusions.items = conclusion_item('context','Evidence status','No complete evaluation evidence is available for an automatic conclusion.');
end
conclusions.model_size = sprintf('%d genes, %d nodes, complexity %d',model.genes.num_genes,model.numNodes,model.expComplexity);
conclusions.disclaimer = 'These statements are generated directly from report metrics and diagnostics. They support review but do not replace domain validation or deployment qualification.';

end

function item = conclusion_item(level,title,text_value)

item.level = level;
item.title = title;
item.text = text_value;

end

function values = development_raw_values(isr,include_validation)

if nargin < 2
    include_validation = false;
end
keys = {'train'};
maximum_index = 1;
if include_validation
    keys{2} = 'validation';
    maximum_index = 2;
end
partitions = isymreg_dataset_partitions(isr,keys);
values = [];
for partition_index = 1:maximum_index
    partition = partitions(partition_index);
    if partition.available
        values = [values;model_values_to_raw( ...
            isr,partition.inputs,partition.response)];
    end
end

end

function values = model_values_to_raw(isr,inputs,response,scaler)

if nargin < 4 || ~valid_report_scaler(scaler)
    scaler = struct;
    if has_response_scaler(isr)
        scaler = isr.userdata.scaler;
    end
end
if isvector(response) && size(response,1) ~= size(inputs,1) && ...
        numel(response) == size(inputs,1)
    response = response(:);
end
if size(inputs,1) ~= size(response,1) || size(response,2) ~= 1
    error('ISYMREG:InvalidReportPartition', ...
        'Report partitions must contain one response per input row.');
end
raw_inputs = inputs;
raw_response = response;
if valid_report_scaler(scaler)
    input_columns = 1:size(inputs,2);
    raw_inputs = isymreg_inverse_scaler(inputs,scaler,input_columns);
    response_column = scaler.columns;
    raw_response = isymreg_inverse_scaler( ...
        response,scaler,response_column);
end
values = [raw_inputs raw_response];

end

function [prediction,components] = evaluate_report_model(isr,resolved_model,input_data)

validateattributes(input_data,{'numeric'},{'2d','real','finite','nonempty'});
input_count = size(input_data,2);
model_input = input_data;
if isfield(isr.userdata,'scaler') && isfield(isr.userdata.scaler,'columns') && ...
        isfield(isr.userdata.scaler,'scale') && isfield(isr.userdata.scaler,'offset')
    model_input = isymreg_apply_scaler(input_data,isr.userdata.scaler,1:input_count);
end
design_matrix = isymreg_evaluate_genes(isr,resolved_model.encoded_genes,model_input);
components = design_matrix.*resolved_model.coefficients';
if has_response_scaler(isr)
    response_column = isr.userdata.scaler.columns;
    response_scale = isr.userdata.scaler.scale(response_column);
    response_offset = isr.userdata.scaler.offset(response_column);
    components = components*response_scale;
    components(:,1) = components(:,1)+response_offset;
end
prediction = sum(components,2);

end
