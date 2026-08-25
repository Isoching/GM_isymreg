function result = isymreg_select_active_samples(source,candidate_inputs,options)

if nargin < 3 || isempty(options)
    options = struct;
end
validateattributes(candidate_inputs,{'numeric'}, ...
    {'2d','real','finite','nonempty'});
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'Active learning options must be a scalar structure.');
end

options = complete_options(options);
[committee,source_diagnostics] = resolve_committee(source,options);
base_isr = committee.base_isr;
training_inputs = resolve_training_inputs(base_isr,options);
if size(training_inputs,2) ~= size(candidate_inputs,2)
    error('ISYMREG:ActiveLearningInputMismatch', ...
        'Candidate and training inputs must have the same number of columns.');
end

[novelty_candidates,novelty_training] = novelty_coordinates( ...
    candidate_inputs,training_inputs,base_isr,options);
[prediction_tensor,models,signatures] = committee_predictions( ...
    committee,candidate_inputs,options);
output_count = size(prediction_tensor,2);
output_overrides = struct;
if ~isempty(options.output_weights)
    output_overrides.output_weights = options.output_weights;
end
if ~isempty(options.output_scale)
    output_overrides.output_scale = options.output_scale;
end
if ~isempty(options.output_names)
    output_overrides.output_names = options.output_names;
end
output_options = isymreg_regression_output_options( ...
    base_isr,output_count,output_overrides);
if isempty(options.output_scale) && strcmp(options.input_scale,'raw')
    output_options.output_scale = output_options.output_scale.* ...
        raw_response_scale(base_isr,output_count,size(candidate_inputs,2));
end

mean_prediction = mean(prediction_tensor,3);
if size(prediction_tensor,3) == 1
    standard_deviation = zeros(size(mean_prediction));
    predictive_variance = zeros(size(mean_prediction));
else
    standard_deviation = std(prediction_tensor,0,3);
    predictive_variance = standard_deviation.^2;
end
scaled_standard_deviation = standard_deviation./output_options.output_scale;
disagreement = sqrt(sum((scaled_standard_deviation.^2).* ...
    output_options.output_weights,2));

[novelty,nearest_training_distance,duplicate_training] = ...
    training_novelty(novelty_candidates,novelty_training, ...
    options.duplicate_tolerance);
[unique_mask,duplicate_candidates] = stable_unique_mask(novelty_candidates);
eligible_mask = unique_mask;
if options.exclude_training
    eligible_mask = eligible_mask & ~duplicate_training;
end
eligible_indices = find(eligible_mask);
if isempty(eligible_indices)
    error('ISYMREG:NoActiveLearningCandidates', ...
        'No eligible candidate remains after duplicate exclusion.');
end

normalized_disagreement = normalize_measure(disagreement,eligible_mask);
normalized_novelty = normalize_measure(novelty,eligible_mask);
base_scores = options.disagreement_weight*normalized_disagreement+ ...
    options.novelty_weight*normalized_novelty;
[selected_indices,selection_scores,selection_diversity,trace] = ...
    greedy_batch_selection(base_scores,novelty_candidates,eligible_mask, ...
    options.batch_size,options.diversity_weight);

degraded = size(prediction_tensor,3) == 1;
degraded_reason = '';
strategy = 'committee_disagreement_novelty_diversity';
if degraded
    degraded_reason = 'Only one committee model is available, so disagreement is zero.';
    strategy = 'novelty_diversity_single_model';
end

result.selected_indices = selected_indices;
result.selected_inputs = candidate_inputs(selected_indices,:);
result.acquisition_scores = base_scores;
result.selected_acquisition_scores = selection_scores;
result.selected_diversity = selection_diversity;
result.committee_prediction_tensor = prediction_tensor;
result.member_prediction_tensor = prediction_tensor;
result.mean_prediction = mean_prediction;
result.standard_deviation = standard_deviation;
result.predictive_variance = predictive_variance;
result.disagreement = disagreement;
result.novelty = novelty;
result.nearest_training_distance = nearest_training_distance;
result.output_count = output_count;
result.output_names = output_options.output_names;
result.output_weights = output_options.output_weights;
result.output_scale = output_options.output_scale;
result.committee_models = models;
result.committee_signatures = signatures;
result.eligible_indices = eligible_indices;
result.excluded_training_indices = find(duplicate_training);
result.excluded_duplicate_indices = find(duplicate_candidates);
result.selection_trace = trace;
result.oracle_called = false;
result.diagnostics = struct('source_type',source_diagnostics.source_type, ...
    'committee_size',size(prediction_tensor,3), ...
    'source_candidate_count',source_diagnostics.source_candidate_count, ...
    'feasible_committee_count',source_diagnostics.feasible_committee_count, ...
    'excluded_infeasible_count',source_diagnostics.excluded_infeasible_count, ...
    'requested_batch_size',options.batch_size, ...
    'selected_batch_size',numel(selected_indices), ...
    'input_scale',options.input_scale,'exclude_training',options.exclude_training, ...
    'degraded',degraded,'degraded_reason',degraded_reason, ...
    'strategy',strategy,'validation_response_accessed',false, ...
    'test_response_accessed',false,'oracle_called',false);

end

function scale = raw_response_scale(isr,output_count,input_count)

if ~isfield(isr,'userdata') || ~isstruct(isr.userdata) || ...
        ~isfield(isr.userdata,'scaler')
    error('ISYMREG:MissingScaler', ...
        'Raw-scale active learning requires userdata.scaler.');
end
scaler = isr.userdata.scaler;
if isfield(scaler,'response_columns') && ~isempty(scaler.response_columns)
    columns = scaler.response_columns;
elseif isfield(scaler,'output_columns') && ~isempty(scaler.output_columns)
    columns = scaler.output_columns;
else
    columns = (scaler.columns-output_count+1):scaler.columns;
end
if ~isnumeric(columns) || ~isvector(columns) || ...
        numel(columns) ~= output_count || any(~isfinite(columns)) || ...
        any(columns < 1) || any(mod(columns,1) ~= 0) || ...
        any(columns > scaler.columns) || ...
        (~isfield(scaler,'response_columns') && ...
        ~isfield(scaler,'output_columns') && ...
        scaler.columns < input_count+output_count)
    error('ISYMREG:ScalerDimensionMismatch', ...
        'The scaler must identify one response column per active-learning output.');
end
scale = reshape(double(scaler.scale(columns)),1,[]);
if any(~isfinite(scale)) || any(scale <= 0)
    error('ISYMREG:ScalerDimensionMismatch', ...
        'Response scaling factors must be finite and positive.');
end

end

function options = complete_options(options)

defaults.batch_size = 1;
defaults.input_scale = 'model';
defaults.training_inputs = [];
defaults.training_input_scale = 'model';
defaults.base_isr = [];
defaults.selector = [];
defaults.output_weights = [];
defaults.output_scale = [];
defaults.output_names = {};
defaults.disagreement_weight = 0.5;
defaults.novelty_weight = 0.3;
defaults.diversity_weight = 0.2;
defaults.exclude_training = true;
defaults.duplicate_tolerance = 1e-12;
defaults.feasible_only = true;
defaults.feasibility_tolerance = [];
defaults.max_committee_size = Inf;
names = fieldnames(defaults);
for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.batch_size,{'numeric'}, ...
    {'scalar','integer','positive','finite'});
validateattributes(options.disagreement_weight,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.novelty_weight,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.diversity_weight,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(options.duplicate_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
if ~(islogical(options.exclude_training) || isnumeric(options.exclude_training)) || ...
        ~isscalar(options.exclude_training)
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'exclude_training must be a logical scalar.');
end
if ~(islogical(options.feasible_only) || isnumeric(options.feasible_only)) || ...
        ~isscalar(options.feasible_only)
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'feasible_only must be a logical scalar.');
end
options.exclude_training = logical(options.exclude_training);
options.feasible_only = logical(options.feasible_only);
if isstring(options.input_scale) && isscalar(options.input_scale)
    options.input_scale = char(options.input_scale);
end
if isstring(options.training_input_scale) && isscalar(options.training_input_scale)
    options.training_input_scale = char(options.training_input_scale);
end
if ~ischar(options.input_scale) || size(options.input_scale,1) ~= 1 || ...
        ~ischar(options.training_input_scale) || ...
        size(options.training_input_scale,1) ~= 1
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'Input scales must be text scalars.');
end
options.input_scale = lower(strtrim(options.input_scale));
options.training_input_scale = lower(strtrim(options.training_input_scale));
if ~ismember(options.input_scale,{'model','raw'}) || ...
        ~ismember(options.training_input_scale,{'model','raw'})
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'Input scales must be model or raw.');
end
if ~isnumeric(options.max_committee_size) || ...
        ~isscalar(options.max_committee_size) || ...
        ~isreal(options.max_committee_size) || ...
        isnan(options.max_committee_size) || ...
        options.max_committee_size <= 0 || ...
        (~isinf(options.max_committee_size) && ...
        mod(options.max_committee_size,1) ~= 0)
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'max_committee_size must be a positive integer or Inf.');
end
weight_sum = options.disagreement_weight+options.novelty_weight+ ...
    options.diversity_weight;
if weight_sum <= 0
    error('ISYMREG:InvalidActiveLearningOptions', ...
        'At least one acquisition component weight must be positive.');
end
options.disagreement_weight = options.disagreement_weight/weight_sum;
options.novelty_weight = options.novelty_weight/weight_sum;
options.diversity_weight = options.diversity_weight/weight_sum;

end

function [committee,diagnostics] = resolve_committee(source,options)

committee.contexts = {};
committee.selectors = {};
committee.base_isr = [];
diagnostics = struct('source_type','','source_candidate_count',0, ...
    'feasible_committee_count',0,'excluded_infeasible_count',0);

if isstruct(source) && isscalar(source) && isfield(source,'members') && ...
        iscell(source.members)
    diagnostics.source_type = 'ensemble';
    committee.contexts = reshape(source.members,1,[]);
    if isfield(source,'selectors') && ~isempty(source.selectors)
        committee.selectors = normalize_selectors(source.selectors,numel(committee.contexts));
    else
        committee.selectors = repmat({[]},1,numel(committee.contexts));
    end
    if isempty(committee.contexts)
        error('ISYMREG:EmptyActiveLearningCommittee', ...
            'The ensemble does not contain any models.');
    end
    committee.base_isr = committee.contexts{1};
    diagnostics.source_candidate_count = numel(committee.contexts);
    diagnostics.feasible_committee_count = numel(committee.contexts);
elseif is_isr_state(source)
    committee.base_isr = source;
    entries = extract_hall_of_fame_entries(source);
    if isempty(entries)
        diagnostics.source_type = 'isr_model';
        committee.contexts = {source};
        committee.selectors = {options.selector};
        diagnostics.source_candidate_count = 1;
        diagnostics.feasible_committee_count = 1;
    else
        diagnostics.source_type = 'isr_hall_of_fame';
        [entries,entry_diagnostics] = feasible_entries(entries,source,options);
        [committee.contexts,committee.selectors] = ...
            hall_of_fame_committee(entries,source,options.max_committee_size);
        diagnostics.source_candidate_count = entry_diagnostics.source_candidate_count;
        diagnostics.feasible_committee_count = entry_diagnostics.feasible_committee_count;
        diagnostics.excluded_infeasible_count = entry_diagnostics.excluded_infeasible_count;
    end
elseif isstruct(source) && isscalar(source) && ...
        (isfield(source,'entries') || isfield(source,'hall_of_fame'))
    if isempty(options.base_isr) || ~is_isr_state(options.base_isr)
        error('ISYMREG:MissingActiveLearningContext', ...
            'A direct Hall of Fame source requires options.base_isr.');
    end
    committee.base_isr = options.base_isr;
    entries = extract_hall_of_fame_entries(source);
    diagnostics.source_type = 'hall_of_fame';
    [entries,entry_diagnostics] = feasible_entries( ...
        entries,committee.base_isr,options);
    [committee.contexts,committee.selectors] = hall_of_fame_committee( ...
        entries,committee.base_isr,options.max_committee_size);
    diagnostics.source_candidate_count = entry_diagnostics.source_candidate_count;
    diagnostics.feasible_committee_count = entry_diagnostics.feasible_committee_count;
    diagnostics.excluded_infeasible_count = entry_diagnostics.excluded_infeasible_count;
else
    error('ISYMREG:InvalidActiveLearningSource', ...
        'Source must be an ISYMREG state, Hall of Fame, or ensemble structure.');
end

if numel(committee.contexts) > options.max_committee_size
    committee.contexts = committee.contexts(1:options.max_committee_size);
    committee.selectors = committee.selectors(1:options.max_committee_size);
end
if isempty(committee.contexts)
    error('ISYMREG:EmptyActiveLearningCommittee', ...
        'No eligible committee model is available.');
end

end

function value = is_isr_state(value)

value = isstruct(value) && isscalar(value) && ...
    isfield(value,'userdata') && isfield(value,'nodes');

end

function entries = extract_hall_of_fame_entries(source)

entries = struct([]);
if isfield(source,'results') && isstruct(source.results) && ...
        isfield(source.results,'hall_of_fame')
    entries = extract_hall_of_fame_entries(source.results.hall_of_fame);
elseif isfield(source,'hall_of_fame')
    entries = extract_hall_of_fame_entries(source.hall_of_fame);
elseif isfield(source,'entries')
    entries = source.entries;
end
if ~isempty(entries) && ~isstruct(entries)
    error('ISYMREG:InvalidHallOfFame', ...
        'Hall of Fame entries must be a structure array.');
end

end

function [entries,diagnostics] = feasible_entries(entries,isr,options)

diagnostics.source_candidate_count = numel(entries);
diagnostics.feasible_committee_count = numel(entries);
diagnostics.excluded_infeasible_count = 0;
if isempty(entries)
    return;
end
if ~options.feasible_only
    return;
end
tolerance = options.feasibility_tolerance;
if isempty(tolerance)
    tolerance = 1e-12;
    if isfield(isr,'selection') && isstruct(isr.selection) && ...
            isfield(isr.selection,'environmental') && ...
            isstruct(isr.selection.environmental) && ...
            isfield(isr.selection.environmental,'feasibility_tolerance') && ...
            ~isempty(isr.selection.environmental.feasibility_tolerance)
        tolerance = isr.selection.environmental.feasibility_tolerance;
    end
end
validateattributes(tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
violations = zeros(numel(entries),1);
if isfield(entries,'constraint_violation')
    for entry_index = 1:numel(entries)
        value = entries(entry_index).constraint_violation;
        if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ...
                ~isfinite(value) || value < 0
            violations(entry_index) = Inf;
        else
            violations(entry_index) = value;
        end
    end
end
feasible = violations <= tolerance;
entries = entries(feasible);
diagnostics.feasible_committee_count = sum(feasible);
diagnostics.excluded_infeasible_count = sum(~feasible);
if isempty(entries)
    error('ISYMREG:NoFeasibleActiveLearningModels', ...
        'The Hall of Fame contains no model within the feasibility tolerance.');
end

end

function [contexts,selectors] = hall_of_fame_committee(entries,isr,max_count)

entries = rank_committee_entries(entries,isr);
count = min(numel(entries),max_count);
contexts = repmat({isr},1,count);
selectors = cell(1,count);
for entry_index = 1:count
    if ~isfield(entries(entry_index),'model') || ...
            ~isstruct(entries(entry_index).model)
        error('ISYMREG:InvalidHallOfFame', ...
            'Every Hall of Fame entry must contain a model structure.');
    end
    selectors{entry_index} = entries(entry_index).model;
end

end

function entries = rank_committee_entries(entries,isr)

entry_count = numel(entries);
validation_status = ones(entry_count,1);
validation_rmse = Inf(entry_count,1);
training_fitness = Inf(entry_count,1);
complexity = Inf(entry_count,1);
signatures = cell(entry_count,1);
for entry_index = 1:entry_count
    entry = entries(entry_index);
    if isfield(entry,'validation') && isstruct(entry.validation) && ...
            isfield(entry.validation,'available') && entry.validation.available && ...
            isfield(entry.validation,'rmse') && ...
            isnumeric(entry.validation.rmse) && isscalar(entry.validation.rmse) && ...
            isfinite(entry.validation.rmse)
        validation_status(entry_index) = 0;
        validation_rmse(entry_index) = entry.validation.rmse;
    end
    if isfield(entry,'training_fitness') && ...
            isnumeric(entry.training_fitness) && ...
            isscalar(entry.training_fitness) && isfinite(entry.training_fitness)
        training_fitness(entry_index) = entry.training_fitness;
    end
    if isfield(entry,'complexity') && isnumeric(entry.complexity) && ...
            isscalar(entry.complexity) && isfinite(entry.complexity)
        complexity(entry_index) = entry.complexity;
    end
    if isfield(entry,'signature')
        signatures{entry_index} = char(entry.signature);
    else
        signatures{entry_index} = '';
    end
end
if isfield(isr,'fitness') && isfield(isr.fitness,'minimisation') && ...
        ~isr.fitness.minimisation
    finite_training = isfinite(training_fitness);
    training_fitness(finite_training) = -training_fitness(finite_training);
end
[~,lexical_order] = sort(signatures);
lexical_rank = zeros(entry_count,1);
lexical_rank(lexical_order) = 1:entry_count;
[~,order] = sortrows([validation_status validation_rmse training_fitness ...
    complexity lexical_rank (1:entry_count)'],1:6);
entries = entries(order);

end

function selectors = normalize_selectors(selectors,count)

if ~iscell(selectors)
    if count == 1
        selectors = {selectors};
    else
        error('ISYMREG:InvalidActiveLearningSource', ...
            'Ensemble selectors must contain one selector per member.');
    end
else
    selectors = reshape(selectors,1,[]);
end
if numel(selectors) ~= count
    error('ISYMREG:InvalidActiveLearningSource', ...
        'Ensemble selectors must contain one selector per member.');
end

end

function training_inputs = resolve_training_inputs(isr,options)

if ~isempty(options.training_inputs)
    training_inputs = options.training_inputs;
elseif isfield(isr,'userdata') && isstruct(isr.userdata) && ...
        isfield(isr.userdata,'xtrain')
    training_inputs = isr.userdata.xtrain;
else
    error('ISYMREG:MissingActiveLearningTrainingInputs', ...
        'Training inputs are required to calculate domain novelty.');
end
validateattributes(training_inputs,{'numeric'}, ...
    {'2d','real','finite','nonempty'});

end

function [candidate_model,training_model] = novelty_coordinates( ...
        candidates,training,isr,options)

candidate_model = candidates;
training_model = training;
if strcmp(options.input_scale,'raw')
    candidate_model = scale_inputs(candidates,isr);
end
if strcmp(options.training_input_scale,'raw')
    training_model = scale_inputs(training,isr);
end

end

function scaled = scale_inputs(values,isr)

if ~isfield(isr,'userdata') || ~isstruct(isr.userdata) || ...
        ~isfield(isr.userdata,'scaler')
    error('ISYMREG:MissingScaler', ...
        'Raw-scale active learning requires userdata.scaler.');
end
scaled = isymreg_apply_scaler(values,isr.userdata.scaler,1:size(values,2));

end

function [tensor,models,signatures] = committee_predictions( ...
        committee,candidate_inputs,options)

member_count = numel(committee.contexts);
tensor = [];
models = cell(1,member_count);
signatures = cell(1,member_count);
raw_scale = strcmp(options.input_scale,'raw');
expected_names = {};
for member_index = 1:member_count
    context = committee.contexts{member_index};
    selector = committee.selectors{member_index};
    [prediction,~,model] = isymreg_predict( ...
        context,candidate_inputs,selector,raw_scale);
    if isempty(tensor)
        tensor = zeros(size(prediction,1),size(prediction,2),member_count);
        expected_names = model.output_names;
    elseif size(prediction,2) ~= size(tensor,2)
        error('ISYMREG:ActiveLearningOutputMismatch', ...
            'All committee models must predict the same number of outputs.');
    elseif ~compatible_output_names(expected_names,model.output_names)
        error('ISYMREG:ActiveLearningOutputOrderMismatch', ...
            'All committee models must use the same output order.');
    end
    tensor(:,:,member_index) = prediction;
    models{member_index} = model;
    signatures{member_index} = isymreg_model_signature( ...
        model.encoded_genes,model.coefficients,context);
end
tensor = reshape(tensor,size(candidate_inputs,1),size(tensor,2),member_count);

end

function compatible = compatible_output_names(first,second)

if numel(first) ~= numel(second)
    compatible = false;
    return;
end
compatible = all(strcmp(first,second));

end

function [novelty,nearest,duplicate] = training_novelty(candidates,training,tolerance)

feature_scale = max(training,[],1)-min(training,[],1);
feature_scale(~isfinite(feature_scale) | feature_scale <= 0) = 1;
scaled_candidates = candidates./feature_scale;
scaled_training = training./feature_scale;
nearest = Inf(size(candidates,1),1);
for training_index = 1:size(training,1)
    delta = scaled_candidates-scaled_training(training_index,:);
    distance = sqrt(sum(delta.^2,2));
    nearest = min(nearest,distance);
end
novelty = nearest;
duplicate = nearest <= tolerance;

end

function [mask,duplicates] = stable_unique_mask(values)

[~,first_indices] = unique(values,'rows','stable');
mask = false(size(values,1),1);
mask(first_indices) = true;
duplicates = ~mask;

end

function normalized = normalize_measure(values,eligible)

normalized = zeros(size(values));
active_values = values(eligible);
minimum = min(active_values);
span = max(active_values)-minimum;
if span > eps(max(1,max(abs(active_values))))
    normalized(eligible) = (active_values-minimum)/span;
end

end

function [selected,scores,diversity_values,trace] = greedy_batch_selection( ...
        base_scores,coordinates,eligible,batch_size,diversity_weight)

selected = zeros(0,1);
scores = zeros(0,1);
diversity_values = zeros(0,1);
trace = repmat(struct('step',0,'selected_index',0,'base_score',0, ...
    'diversity',0,'acquisition_score',0),0,1);
available = eligible;
feature_scale = max(coordinates(eligible,:),[],1)- ...
    min(coordinates(eligible,:),[],1);
feature_scale(~isfinite(feature_scale) | feature_scale <= 0) = 1;
scaled_coordinates = coordinates./feature_scale;
target_count = min(batch_size,sum(available));

for step = 1:target_count
    diversity = zeros(size(base_scores));
    if ~isempty(selected)
        minimum_distance = Inf(size(base_scores));
        for selected_index = reshape(selected,1,[])
            delta = scaled_coordinates-scaled_coordinates(selected_index,:);
            minimum_distance = min(minimum_distance,sqrt(sum(delta.^2,2)));
        end
        diversity = normalize_measure(minimum_distance,available);
    end
    current_scores = base_scores+diversity_weight*diversity;
    current_scores(~available) = -Inf;
    best_score = max(current_scores);
    chosen = find(current_scores == best_score,1,'first');
    selected(end+1,1) = chosen;
    scores(end+1,1) = current_scores(chosen);
    diversity_values(end+1,1) = diversity(chosen);
    trace(end+1,1) = struct('step',step,'selected_index',chosen, ...
        'base_score',base_scores(chosen),'diversity',diversity(chosen), ...
        'acquisition_score',current_scores(chosen));
    available(chosen) = false;
end

end
