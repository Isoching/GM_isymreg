function isr = isymreg_finalize_model_selection(isr)

if locked_selection_present(isr)
    if finalized_selection_available(isr)
        return;
    end
    error('ISYMREG:InvalidTestAudit', ...
        'The locked final selection has a missing or invalid test audit and will not be evaluated again.');
end
if finalized_selection_available(isr)
    return;
end
isr.results = remove_fields(isr.results,{'selected','selection','test_audit','testbest','valbest'});
isr.results.best = remove_fields(isr.results.best,{'r2test','testfitness'});

selection = struct('locked',false,'basis','unavailable','status','unavailable', ...
    'selected_hof_index',[],'candidate_count',0,'valid_validation_count',0, ...
    'validation_evaluation_count',0, ...
    'feasible_candidate_count',0,'constraint_status','unavailable', ...
    'candidate_source','hall_of_fame','test_used_for_selection',false, ...
    'test_evaluation_count',0);

[entries,store_entries,selection] = selection_entries(isr,selection);
if isempty(entries)
    selection.status = 'No valid model candidate was available.';
    isr.results.selection = selection;
    isr.results.test_audit = empty_test_audit('',selection.status);
    return;
end
selection.candidate_count = numel(entries);
[entries,eligible_indices,selection] = ...
    constraint_eligible_entries(entries,isr,selection);
partitions = isymreg_dataset_partitions(isr,'validation');
validation_available = partitions(2).available && isymreg_is_regression_fitness(isr);

if validation_available
    for eligible_position = 1:numel(eligible_indices)
        entry_index = eligible_indices(eligible_position);
        selection.validation_evaluation_count = ...
            selection.validation_evaluation_count+1;
        try
            score = isymreg_evaluate_partition( ...
                isr,entries(entry_index).model,'validation','model_selection');
            entries(entry_index).validation = compact_validation(score);
        catch exception
            entries(entry_index).validation = failed_validation(exception.message);
        end
    end
    validation_available_mask = reshape(arrayfun( ...
        @(entry_index) entries(entry_index).validation.available, ...
        eligible_indices),[],1);
    valid_indices = eligible_indices(validation_available_mask);
else
    valid_indices = [];
end

selection.valid_validation_count = numel(valid_indices);
if ~isempty(valid_indices)
    selected_index = select_validation_entry(entries,valid_indices,isr.fitness.minimisation);
    selection.basis = 'validation';
    selection.status = 'Selected from the global Hall of Fame using validation RMSE.';
else
    selected_index = select_training_entry( ...
        entries,isr.fitness.minimisation,eligible_indices);
    if validation_available
        selection.basis = 'training_fallback';
        selection.status = 'Validation failed for every Hall of Fame candidate; selected by training fitness.';
    else
        selection.basis = 'training';
        selection.status = 'No validation partition was available; selected by training fitness.';
    end
end

if store_entries
    isr.results.hall_of_fame.entries = entries;
end
selection.selected_hof_index = selected_index;
selected = result_from_entry(entries(selected_index),selection.basis);
selected = attach_training_metrics(isr,selected);
if strcmp(selection.basis,'validation')
    selected.valfitness = entries(selected_index).validation.rmse;
    selected.r2val = entries(selected_index).validation.r2;
    selected.validation_metrics = validation_metrics( ...
        entries(selected_index).validation);
end

selection.locked = true;
isr.results.selection = selection;
isr.results.selected = selected;
if strcmp(selection.basis,'validation')
    isr.results.valbest = selected;
end

[selected,audit] = audit_test_partition(isr,selected);
isr.results.selected = selected;
if isfield(isr.results,'valbest')
    isr.results.valbest = selected;
end
if same_result_model(isr,isr.results.best,selected)
    isr.results.best = copy_test_metrics(isr.results.best,selected);
end
isr.results.test_audit = audit;
isr.results.selection.test_evaluation_count = audit.evaluation_count;
isr.results.selection.locked = true;

end

function [entries,eligible,selection] = ...
        constraint_eligible_entries(entries,isr,selection)

entries = refresh_entry_constraints(entries,isr);
if ~isfield(entries,'constraint_violation')
    [entries.constraint_violation] = deal(0);
end
if ~isfield(entries,'physical')
    [entries.physical] = deal(struct);
end
violation = reshape([entries.constraint_violation],[],1);
violation(isnan(violation) | violation < 0) = Inf;
tolerance = 1e-12;
if isfield(isr,'selection') && isfield(isr.selection,'environmental') && ...
        isfield(isr.selection.environmental,'feasibility_tolerance')
    tolerance = isr.selection.environmental.feasibility_tolerance;
end
eligible = find(violation <= tolerance);
selection.feasible_candidate_count = numel(eligible);
if isempty(eligible)
    minimum_violation = min(violation);
    if isfinite(minimum_violation)
        comparison_tolerance = max(tolerance,eps(max(1,minimum_violation)));
        eligible = find(abs(violation-minimum_violation) <= comparison_tolerance);
    else
        eligible = (1:numel(entries))';
    end
    selection.constraint_status = 'minimum_violation_fallback';
else
    selection.constraint_status = 'feasible_only';
end

end

function entries = refresh_entry_constraints(entries,isr)

for entry_index = 1:numel(entries)
    if isfield(entries,'base_constraint_violation')
        base_violation = entries(entry_index).base_constraint_violation;
    elseif isfield(entries,'constraint_violation')
        base_violation = entries(entry_index).constraint_violation;
    else
        base_violation = 0;
    end
    [entries(entry_index).constraint_violation, ...
        entries(entry_index).complexity_constraint_violation, ...
        entries(entry_index).complexity_constraint_limit] = ...
        isymreg_hof_constraint_value( ...
        isr,base_violation,entries(entry_index).complexity);
    entries(entry_index).base_constraint_violation = base_violation;
end

end

function [entries,store_entries,selection] = selection_entries(isr,selection)

entries = struct([]);
store_entries = false;
if isfield(isr.results,'hall_of_fame') && ...
        isfield(isr.results.hall_of_fame,'entries') && ...
        ~isempty(isr.results.hall_of_fame.entries)
    entries = isr.results.hall_of_fame.entries;
    store_entries = true;
    return;
end
entry = training_best_entry(isr);
if ~isempty(entry)
    entries = entry;
    selection.candidate_source = 'training_best_fallback';
end

end

function entry = training_best_entry(isr)

entry = struct([]);
if ~isfield(isr.results,'best') || ...
        ~isfield(isr.results.best,'individual') || ...
        isempty(isr.results.best.individual) || ...
        ~isfield(isr.results.best,'returnvalues')
    return;
end
best = isr.results.best;
try
    model = isymreg_resolve_model(isr,best);
    [signature,canonical_identity] = isymreg_model_signature( ...
        model.encoded_genes,model.coefficients,isr);
catch
    return;
end
model.selector = 'training_best_fallback';
model.source = 'training_best_fallback';
validation = failed_validation('Not evaluated.');
provenance = struct('run',numeric_result_field(best,'foundatrun',0), ...
    'generation',numeric_result_field(best,'foundatgen',0), ...
    'population_index',0);
entry = struct('signature',signature,'canonical_identity',canonical_identity, ...
    'model',model,'training_fitness',numeric_result_field(best,'fitness',Inf), ...
    'complexity',numeric_result_field(best,'complexity', ...
    isymreg_tree_complexity(model.encoded_genes)), ...
    'node_count',numeric_result_field(best,'nodecount', ...
    isymreg_tree_node_count(model.encoded_genes)), ...
    'constraint_violation',numeric_result_field(best,'constraint_violation',0), ...
    'physical',struct_result_field(best,'physical'), ...
    'validation',validation,'provenance',provenance);

end

function validation = compact_validation(score)

metrics = compact_metrics(score.metrics);
validation = validation_from_metrics(score.available,metrics,score.message);

end

function validation = failed_validation(message)

validation = validation_from_metrics(false,empty_metrics,message);

end

function selected_index = select_validation_entry(entries,valid_indices,minimisation)

valid_indices = reshape(valid_indices,[],1);
validation_rmse = reshape( ...
    arrayfun(@(index) entries(index).validation.rmse,valid_indices),[],1);
complexity = reshape( ...
    arrayfun(@(index) entries(index).complexity,valid_indices),[],1);
training_fitness = reshape( ...
    arrayfun(@(index) entries(index).training_fitness,valid_indices),[],1);
if ~minimisation
    training_fitness = -training_fitness;
end
[run_values,generation_values,population_values,lexical_rank] = ...
    provenance_columns(entries,valid_indices);
[~,order] = sortrows([validation_rmse complexity training_fitness run_values ...
    generation_values population_values lexical_rank],1:7);
selected_index = valid_indices(order(1));

end

function selected_index = select_training_entry(entries,minimisation,indices)

if nargin < 3 || isempty(indices)
    indices = (1:numel(entries))';
else
    indices = reshape(indices,[],1);
end
training_fitness = reshape([entries(indices).training_fitness],[],1);
if ~minimisation
    training_fitness = -training_fitness;
end
complexity = reshape([entries(indices).complexity],[],1);
[run_values,generation_values,population_values,lexical_rank] = ...
    provenance_columns(entries,indices);
[~,order] = sortrows([training_fitness complexity run_values generation_values ...
    population_values lexical_rank],1:6);
selected_index = indices(order(1));

end

function [runs,generations,population_indices,lexical_rank] = provenance_columns(entries,indices)

runs = reshape(arrayfun(@(index) entries(index).provenance.run,indices),[],1);
generations = reshape(arrayfun(@(index) entries(index).provenance.generation,indices),[],1);
population_indices = reshape( ...
    arrayfun(@(index) entries(index).provenance.population_index,indices),[],1);
signatures = arrayfun(@(index) entries(index).signature,indices,'UniformOutput',false);
[~,lexical_order] = sort(signatures);
lexical_rank = zeros(numel(indices),1);
lexical_rank(lexical_order) = 1:numel(indices);

end

function result = result_from_entry(entry,basis)

result.about = 'Final model selected without using the test partition';
result.fitness = entry.training_fitness;
result.complexity = entry.complexity;
result.nodecount = entry.node_count;
result.individual = entry.model.encoded_genes;
result.returnvalues = entry.model.coefficients;
result.eval_individual = entry.model.evaluation_strings;
result.foundatgen = entry.provenance.generation;
result.foundatrun = entry.provenance.run;
result.signature = entry.signature;
result.selection_basis = basis;
result.constraint_violation = entry.constraint_violation;
result.physical = entry.physical;
if isfield(entry.model,'output_count')
    result.output_count = entry.model.output_count;
end
if isfield(entry.model,'output_names')
    result.output_names = entry.model.output_names;
end

end

function result = attach_training_metrics(isr,result)

try
    score = isymreg_evaluate_partition(isr,result,'train','analysis');
    result.r2train = score.metrics.r2;
    result.trainrmse = score.metrics.rmse;
    result.training_metrics = compact_metrics(score.metrics);
catch
    result.r2train = NaN;
    result.trainrmse = Inf;
    result.training_metrics = empty_metrics;
end

end

function [selected,audit] = audit_test_partition(isr,selected)

partitions = isymreg_dataset_partitions(isr,'test');
audit = empty_test_audit(selected.signature,partitions(3).message);
if ~partitions(3).available || ~isymreg_is_regression_fitness(isr)
    return;
end

audit.evaluation_count = 1;
try
    score = evaluate_final_test_once(isr,selected,partitions(3));
    audit.available = score.available;
    audit.message = score.message;
    audit.metrics = compact_metrics(score.metrics);
    audit.full_metrics = score.metrics;
    audit.prediction = score.prediction;
    audit.design_matrix = score.design_matrix;
    audit.gene_outputs = score.gene_outputs;
    audit.inputs = score.inputs;
    audit.response = score.response;
    audit.dataset_signature = struct( ...
        'inputs',isymreg_hash_numeric_data(score.inputs), ...
        'response',isymreg_hash_numeric_data(score.response));
    audit.output_options = score.output_options;
    if isfield(isr.userdata,'scaler')
        audit.scaler = isr.userdata.scaler;
    end
    if score.available
        selected.testfitness = score.metrics.rmse;
        selected.r2test = score.metrics.r2;
        selected.test_metrics = compact_metrics(score.metrics);
    end
catch exception
    audit.message = exception.message;
end

function score = evaluate_final_test_once(isr,selected,partition)

model = isymreg_resolve_model(isr,selected);
[design_matrix,gene_outputs] = isymreg_evaluate_genes( ...
    isr,model.evaluation_strings,partition.inputs, ...
    struct('partition','test','expression_format','decoded'));
prediction = design_matrix*model.coefficients;
output_options = isymreg_regression_output_options( ...
    isr,size(partition.response,2));
metrics = isymreg_regression_metrics( ...
    partition.response,prediction,output_options);
score = struct('available',true,'message','', ...
    'metrics',metrics,'prediction',prediction, ...
    'design_matrix',design_matrix,'gene_outputs',gene_outputs, ...
    'inputs',partition.inputs,'response',partition.response, ...
    'output_options',output_options);

end

end

function audit = empty_test_audit(signature,message)

metrics = empty_metrics;
audit = struct('schema_version',1,'available',false,'message',message, ...
    'model_signature',signature, ...
    'evaluation_count',0,'metrics',metrics,'full_metrics',struct, ...
    'prediction',[],'design_matrix',[],'gene_outputs',[], ...
    'inputs',[],'response',[],'dataset_signature',struct, ...
    'output_options',struct,'scaler',struct);

end

function metrics = compact_metrics(source)

metrics = struct('r2',source.r2,'rmse',source.rmse,'mse',source.mse, ...
    'sse',source.sse,'mae',source.mae,'maxe',source.maxe, ...
    'r',optional_field(source,'r',NaN), ...
    'aggregate',optional_field(source,'aggregate',struct), ...
    'per_output',optional_field(source,'per_output',struct), ...
    'output_count',optional_field(source,'output_count',1), ...
    'output_names',{optional_field(source,'output_names',{'y'})}, ...
    'output_weights',optional_field(source,'output_weights',1), ...
    'output_scale',optional_field(source,'output_scale',1));

end

function metrics = empty_metrics

metrics = struct('r2',NaN,'rmse',Inf,'mse',Inf,'sse',Inf, ...
    'mae',Inf,'maxe',Inf,'r',NaN,'aggregate',struct, ...
    'per_output',struct,'output_count',0,'output_names',{{}}, ...
    'output_weights',[],'output_scale',[]);

end

function validation = validation_from_metrics(available,metrics,message)

validation = struct('available',available,'rmse',metrics.rmse, ...
    'r2',metrics.r2,'mse',metrics.mse,'sse',metrics.sse, ...
    'mae',metrics.mae,'maxe',metrics.maxe,'r',metrics.r, ...
    'aggregate',metrics.aggregate,'per_output',metrics.per_output, ...
    'output_count',metrics.output_count,'output_names',{metrics.output_names}, ...
    'output_weights',metrics.output_weights,'output_scale',metrics.output_scale, ...
    'message',message);

end

function metrics = validation_metrics(validation)

metrics = rmfield(validation,{'available','message'});

end

function value = optional_field(source,name,default_value)

if isfield(source,name)
    value = source.(name);
else
    value = default_value;
end

end

function value = finalized_selection_available(isr)

try
    audit = isymreg_get_test_audit(isr,'selected');
    value = isfield(audit,'evaluation_count') && ...
        isnumeric(audit.evaluation_count) && ...
        isscalar(audit.evaluation_count) && ...
        ismember(audit.evaluation_count,[0 1]);
catch
    value = false;
end

end

function value = locked_selection_present(isr)

value = isfield(isr,'results') && isstruct(isr.results) && ...
    isfield(isr.results,'selection') && ...
    isstruct(isr.results.selection) && ...
    isfield(isr.results.selection,'locked') && ...
    isscalar(isr.results.selection.locked) && ...
    logical(isr.results.selection.locked);

end

function value = numeric_result_field(result,name,default_value)

value = default_value;
if isfield(result,name) && isnumeric(result.(name)) && ...
        isscalar(result.(name)) && isreal(result.(name)) && ...
        ~isnan(result.(name))
    value = double(result.(name));
end

end

function value = struct_result_field(result,name)

value = struct;
if isfield(result,name) && isstruct(result.(name)) && ...
        isscalar(result.(name))
    value = result.(name);
end

end

function value = same_result_model(isr,first,second)

value = false;
if ~isfield(first,'individual') || isempty(first.individual) || ...
        ~isfield(first,'returnvalues') || ~isfield(second,'signature')
    return;
end
try
    value = strcmp(isymreg_model_signature( ...
        first.individual,first.returnvalues,isr),second.signature);
catch
    value = false;
end

end

function first = copy_test_metrics(first,second)

if isfield(second,'testfitness')
    first.testfitness = second.testfitness;
end
if isfield(second,'r2test')
    first.r2test = second.r2test;
end
if isfield(second,'test_metrics')
    first.test_metrics = second.test_metrics;
end

end

function value = remove_fields(value,names)

present = names(isfield(value,names));
if ~isempty(present)
    value = rmfield(value,present);
end

end
