function tests = test_isymreg_model_selection

tests = functiontests(localfunctions);

end

function setupOnce(test_case)

test_case.TestData.original_path = path;
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

end

function teardownOnce(test_case)

path(test_case.TestData.original_path);

end

function test_hall_of_fame_retains_earlier_generations(test_case)

isr = manual_archive_state;
isr.state.count = 1;
isr.pop = {{'x1'};{'plus(x1,[1])'}};
isr.fitness.values = [0.2;0.3];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr = isymreg_update_hall_of_fame(isr);
first_signatures = {isr.results.hall_of_fame.entries.signature};

isr.state.count = 2;
isr.pop = {{'minus(x1,[1])'};{'times(x1,x1)'}};
isr.fitness.values = [0.1;0.4];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr = isymreg_update_hall_of_fame(isr);

hall_of_fame = isr.results.hall_of_fame;
verifyEqual(test_case,hall_of_fame.total_seen,4);
verifyEqual(test_case,hall_of_fame.valid_seen,4);
verifyEqual(test_case,numel(hall_of_fame.entries),4);
verifyTrue(test_case,all(ismember(first_signatures,{hall_of_fame.entries.signature})));
verifyTrue(test_case,isinf(hall_of_fame.max_entries));
verifyTrue(test_case,any(arrayfun(@(entry) entry.provenance.generation, ...
    hall_of_fame.entries) == 0));

end

function test_hall_of_fame_uses_canonical_ast_identity(test_case)

isr = manual_archive_state;
isr.nodes.functions.arity = [2 2 2 3 3];
isr.nodes.functions.active = true(1,5);
isr.nodes.functions.num_active = 5;
isr.nodes.functions.afid = 'abcdf';
isr.nodes.functions.active_name_UC = ...
    cellfun(@upper,isr.nodes.functions.name,'UniformOutput',false);
isr.pop = {{'plus(x1,[1.0])'};{'c(x1,[1e0])'}};
isr.fitness.values = [0.1;0.1];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr = isymreg_update_hall_of_fame(isr);
verifyEqual(test_case,numel(isr.results.hall_of_fame.entries),1);
verifyEqual(test_case,isr.results.hall_of_fame.duplicate_count,1);
verifySubstring(test_case,isr.results.hall_of_fame.entries.signature,'sha256:');
verifyNotEmpty(test_case,isr.results.hall_of_fame.entries.canonical_identity);

end

function test_validation_selection_does_not_use_test(test_case)

isr = manual_archive_state;
isr.userdata.xtrain = [-1;0;1];
isr.userdata.ytrain = [-1;0;1];
isr.userdata.xval = [-2;-0.5;0.5;2];
isr.userdata.yval = [2;0.5;-0.5;-2];
isr.userdata.xtest = [-3;-1;1;3];
isr.userdata.ytest = [-3;-1;1;3];
isr.pop = {{'x1'};{'x1'}};
isr.fitness.values = [0.1;0.2];
isr.fitness.returnvalues = {[0;1];[0;-1]};
isr.results.best = legacy_result(isr,1);
isr = isymreg_update_hall_of_fame(isr);
isr = isymreg_finalize_model_selection(isr);

expected_signature = isymreg_model_signature({'x1'},[0;-1],isr);
verifyEqual(test_case,isr.results.selected.signature,expected_signature);
verifyEqual(test_case,isr.results.selection.basis,'validation');
verifyFalse(test_case,isr.results.selection.test_used_for_selection);
verifyEqual(test_case,isr.results.selection.validation_evaluation_count,2);
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);
verifyEqual(test_case,isr.results.test_audit.model_signature,expected_signature);
verifyGreaterThan(test_case,isr.results.test_audit.metrics.rmse,0);
verifyFalse(test_case,isfield(isr.results,'testbest'));
verifyTrue(test_case,all(~isfield(isr.results.hall_of_fame.entries,'test')));
stored_audit = isr.results.test_audit;
isr.userdata.ytest = isr.userdata.ytest+1000;
isr = isymreg_finalize_model_selection(isr);
verifyEqual(test_case,isr.results.test_audit,stored_audit);
verifyError(test_case,@() isymreg_evaluate_partition( ...
    isr,'selected','test','analysis'),'ISYMREG:TestPartitionLocked');
verifyEqual(test_case,isymreg_get_test_audit(isr,'selected'),stored_audit);
wrong_model = struct('encoded_genes',{{'x1'}},'coefficients',[0;2]);
verifyError(test_case,@() isymreg_get_test_audit(isr,wrong_model), ...
    'ISYMREG:TestAuditModelMismatch');

corrupted = isr;
corrupted.results.test_audit.response(1) = ...
    corrupted.results.test_audit.response(1)+1;
verifyError(test_case,@() isymreg_get_test_audit(corrupted,'selected'), ...
    'ISYMREG:InvalidTestAudit');
verifyError(test_case,@() isymreg_finalize_model_selection(corrupted), ...
    'ISYMREG:InvalidTestAudit');
verifyEqual(test_case,corrupted.results.test_audit.evaluation_count,1);

missing_fingerprint = isr;
missing_fingerprint.results.test_audit = rmfield( ...
    missing_fingerprint.results.test_audit,'dataset_signature');
verifyError(test_case,@() isymreg_get_test_audit( ...
    missing_fingerprint,'selected'),'ISYMREG:InvalidTestAudit');

corrupt_prediction = isr;
corrupt_prediction.results.test_audit.prediction(1) = ...
    corrupt_prediction.results.test_audit.prediction(1)+1;
verifyError(test_case,@() isymreg_get_test_audit( ...
    corrupt_prediction,'selected'),'ISYMREG:InvalidTestAudit');

end

function test_test_response_cannot_change_selected_model(test_case)

first = isymreg_run(@(isr) selection_config(isr,0,1,true),23);
second = isymreg_run(@(isr) selection_config(isr,1000,1,true),23);

verifyEqual(test_case,first.results.selected.signature,second.results.selected.signature);
verifyEqual(test_case,{first.results.hall_of_fame.entries.signature}, ...
    {second.results.hall_of_fame.entries.signature});
verifyEqual(test_case,first.results.history.bestfitness,second.results.history.bestfitness);
verifyNotEqual(test_case,first.results.test_audit.metrics.rmse, ...
    second.results.test_audit.metrics.rmse);
verifyEqual(test_case,first.results.test_audit.evaluation_count,1);
verifyEqual(test_case,second.results.test_audit.evaluation_count,1);

end

function test_validation_evaluation_count_includes_failed_attempts(test_case)

isr = manual_archive_state;
isr.userdata.xtrain = [-1;0;1];
isr.userdata.ytrain = [-1;0;1];
isr.userdata.xval = [-2;2];
isr.userdata.yval = [-2;2];
isr.userdata.xtest = [-3;3];
isr.userdata.ytest = [-3;3];
isr.pop = {{'x1'};{'plus(x1,[1])'}};
isr.fitness.values = [0.1;0.2];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr.results.best = legacy_result(isr,1);
isr = isymreg_update_hall_of_fame(isr);
isr.results.hall_of_fame.entries(2).model.coefficients = NaN(2,1);
isr = isymreg_finalize_model_selection(isr);

verifyEqual(test_case,isr.results.selection.validation_evaluation_count,2);
verifyEqual(test_case,isr.results.selection.valid_validation_count,1);
verifyEqual(test_case,isr.results.selection.basis,'validation');
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);

end

function test_search_evaluation_counts_population_slots_and_cache_hits(test_case)

isr = isymreg_run(@search_counter_config,59);
evaluations = isr.results.search_evaluations;

verifyEqual(test_case,evaluations.population_slots,16);
verifyEqual(test_case,evaluations.generations,2);
verifyEqual(test_case,evaluations.fitness_calls+evaluations.fitness_cache_hits, ...
    evaluations.population_slots);
verifyGreaterThan(test_case,evaluations.fitness_calls,0);
verifyGreaterThan(test_case,evaluations.fitness_cache_hits,0);

end

function test_evolution_state_seals_and_restores_test_holdout(test_case)

isr = isymreg_run(@holdout_seal_config,29);
verifyTrue(test_case,isr.state.test_holdout_was_sealed);
verifyEqual(test_case,isr.userdata.xtest,[-1.2;-0.6;0.3;0.9]);
verifyEqual(test_case,isr.userdata.ytest, ...
    1+2*isr.userdata.xtest+0.5*isr.userdata.xtest.^2);
verifyTrue(test_case,isfield(isr.userdata,'raw_data'));
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);

end

function test_checkpoint_contains_sealed_holdout(test_case)

original_folder = pwd;
checkpoint_folder = tempname;
mkdir(checkpoint_folder);
cleanup = onCleanup(@() remove_checkpoint_folder( ...
    original_folder,checkpoint_folder));
cd(checkpoint_folder);
isymreg_run(@checkpoint_config,43);
stored = load(fullfile(checkpoint_folder,'isymreg_checkpoint.mat'),'isr');

verifyTrue(test_case,isfield(stored.isr.userdata,'xtest'));
verifyTrue(test_case,isfield(stored.isr.userdata,'ytest'));
verifyTrue(test_case,isfield(stored.isr.userdata,'raw_data'));
verifyEqual(test_case,stored.isr.userdata.xtest,[-1.2;-0.6;0.3;0.9]);
clear cleanup

end

function test_multirun_rejects_inconsistent_scaler_metadata(test_case)

verifyError(test_case,@() isymreg_run(@metadata_mismatch_config,47), ...
    'ISYMREG:InconsistentRunDatasets');

end

function test_multirun_merges_hall_of_fame_before_selection(test_case)

isr = isymreg_run(@(state) selection_config(state,0,2,true),31);
runs = arrayfun(@(entry) entry.provenance.run,isr.results.hall_of_fame.entries);

verifyEqual(test_case,isr.results.hall_of_fame.total_seen,16);
verifyTrue(test_case,any(runs == 1));
verifyTrue(test_case,any(runs == 2));
verifyEqual(test_case,isr.results.selection.candidate_count, ...
    numel(isr.results.hall_of_fame.entries));
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);
verifyFalse(test_case,isfield(isr.results,'testbest'));

end

function test_training_fallback_without_validation(test_case)

isr = isymreg_run(@(state) selection_config(state,0,1,false),37);

verifyEqual(test_case,isr.results.selection.basis,'training');
verifyEqual(test_case,isr.results.selection.validation_evaluation_count,0);
verifyTrue(test_case,isfield(isr.results,'selected'));
verifyFalse(test_case,isfield(isr.results,'valbest'));
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);

end

function test_archive_disabled_uses_training_best(test_case)

isr = manual_archive_state;
isr.selection.hall_of_fame.enabled = false;
isr.userdata.xtrain = [-1;0;1];
isr.userdata.ytrain = [-1;0;1];
isr.userdata.xval = [-2;2];
isr.userdata.yval = [-2;2];
isr.userdata.xtest = [-3;3];
isr.userdata.ytest = [-3;3];
isr.pop = {{'x1'};{'plus(x1,[1])'}};
isr.fitness.values = [0.1;0.2];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr.results.best = legacy_result(isr,1);
isr = isymreg_update_hall_of_fame(isr);
isr = isymreg_finalize_model_selection(isr);

verifyEqual(test_case,isr.results.selection.candidate_source, ...
    'training_best_fallback');
verifyEqual(test_case,isr.results.selection.candidate_count,1);
verifyEqual(test_case,isr.results.selected.signature, ...
    isymreg_model_signature({'x1'},[0;1],isr));
verifyEqual(test_case,isr.results.test_audit.evaluation_count,1);

end

function test_finite_archive_ranks_feasible_models_by_fitness(test_case)

isr = manual_archive_state;
isr.selection.hall_of_fame.max_entries = 1;
isr.selection.environmental.feasibility_tolerance = 1e-3;
isr.pop = {{'x1'};{'plus(x1,[1])'}};
isr.fitness.values = [0.1;0.2];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr.fitness.constraint_violation = [9e-4;0];
expected_signature = isymreg_model_signature({'x1'},[0;1],isr);
isr = isymreg_update_hall_of_fame(isr);

verifyEqual(test_case,numel(isr.results.hall_of_fame.entries),1);
verifyEqual(test_case,isr.results.hall_of_fame.entries.signature,expected_signature);
verifyTrue(test_case,isr.results.hall_of_fame.truncated);

end

function test_hall_of_fame_applies_current_complexity_limit(test_case)

isr = manual_archive_state;
isr.selection.environmental.enable = true;
isr.selection.environmental.complexity_violation_scale = 2;
isr.evolution.complexity_control.enable = true;
isr.evolution.complexity_control.initial_limit = 1;
isr.state.complexity_control.soft_limit = 1;
isr.pop = {{'x1'};{'plus(x1,[1])'}};
isr.fitness.values = [0.1;0.2];
isr.fitness.returnvalues = {[0;1];[0;1]};
isr.fitness.constraint_violation = [0;0];
isr = isymreg_update_hall_of_fame(isr);

entries = isr.results.hall_of_fame.entries;
complexity = reshape([entries.complexity],[],1);
violation = reshape([entries.constraint_violation],[],1);
verifyEqual(test_case,violation,2*max(0,complexity-1),'AbsTol',1e-12);
verifyGreaterThan(test_case,max(violation),0);

isr.state.complexity_control.soft_limit = 20;
isr = isymreg_update_hall_of_fame(isr);
entries = isr.results.hall_of_fame.entries;
verifyEqual(test_case,[entries.constraint_violation],[0 0], ...
    'AbsTol',1e-12);
verifyEqual(test_case,[entries.complexity_constraint_limit],[20 20]);
verifyEqual(test_case,isr.results.hall_of_fame.duplicate_count,2);

end

function test_overlapping_split_indices_are_rejected(test_case)

isr = selection_config(isymreg_defaults(),0,1,true);
isr.userdata.split.indices.validation(1) = isr.userdata.split.indices.train(1);
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:OverlappingDatasetPartitions');

end

function test_historical_testbest_remains_resolvable(test_case)

isr = isymreg_run(@(state) selection_config(state,0,1,true),41);
selected_signature = isr.results.selected.signature;
isr.results.testbest = isr.results.selected;
isr.results = rmfield(isr.results,'selected');
model = isymreg_resolve_model(isr,'testbest');

verifyEqual(test_case,isymreg_model_signature( ...
    model.encoded_genes,model.coefficients,isr),selected_signature);

end

function test_report_uses_only_signature_matched_test_audit(test_case)

isr = isymreg_run(@(state) selection_config(state,0,1,true),43);
audit = isr.results.test_audit;
model = isymreg_model_to_struct(isr,'selected',false,false,true);
model.test.ypred = repmat(1e8,size(audit.prediction));
test_indices = isr.userdata.split.indices.test;
isr.userdata.raw_data(test_indices,:) = 1e9;
isr.userdata.xtest = 'forbidden-live-test-input';
isr.userdata.ytest = {'forbidden-live-test-response'};
report_data.ensemble.source = 'isymreg_train_ensemble';
report_data.ensemble.members = {isr;isr};
report_data.ensemble.selectors = {'selected';'selected'};
[~,datasets,~,advanced] = isymreg_build_report_data( ...
    isr,model,'audit_isolation',report_data);

verifyEqual(test_case,datasets(3).actual_model,audit.response,'AbsTol',0);
verifyEqual(test_case,datasets(3).predicted_model,audit.prediction,'AbsTol',0);
test_rows = strcmp(advanced.raw_data.partitions,'Test');
verifyEqual(test_case,sum(test_rows),size(audit.response,1));
verifyEqual(test_case,advanced.raw_data.values(test_rows,:), ...
    [audit.inputs audit.response],'AbsTol',0);
verifyFalse(test_case,any(advanced.raw_data.values(:) == 1e9));
verifyEqual(test_case,advanced.uncertainty.input_data,isr.userdata.xtrain,'AbsTol',0);
verifyEqual(test_case,advanced.gene_contribution.sample_count, ...
    size(isr.userdata.xtrain,1));
verifyEqual(test_case,size(advanced.extrapolation.audit_data,1), ...
    size(isr.userdata.xtrain,1)+size(isr.userdata.xval,1));

unlocked = isr;
unlocked.results.selection.locked = false;
[~,unlocked_datasets,~,unlocked_advanced] = isymreg_build_report_data( ...
    unlocked,model,'unlocked_report',struct);
verifyFalse(test_case,unlocked_datasets(3).available);
verifyFalse(test_case,any(strcmp(unlocked_advanced.raw_data.partitions,'Test')));

wrong_selector = struct('encoded_genes',{{'x1'}},'coefficients',[0;7]);
wrong_model = isymreg_model_to_struct(isr,wrong_selector,false,false,true);
[~,wrong_datasets,~,wrong_advanced] = isymreg_build_report_data( ...
    isr,wrong_model,'wrong_model_report',struct);
verifyFalse(test_case,wrong_datasets(3).available);
verifyFalse(test_case,any(strcmp(wrong_advanced.raw_data.partitions,'Test')));

end

function test_test_residuals_are_immutable_audit_data(test_case)

isr = isymreg_run(@(state) selection_config(state,0,1,true),47);
audit = isr.results.test_audit;
isr.userdata.xtest = complex(Inf,1);
isr.userdata.ytest = {NaN};
options = struct('Partition','test','MaxTau',1);
[residual,statistics] = isymreg_residual_analysis(isr,'selected',options);

expected = audit.response-audit.prediction;
verifyEqual(test_case,residual,expected,'AbsTol',0);
verifyEqual(test_case,statistics.MSE,mean(expected.^2),'AbsTol',1e-14);
knockout_options = struct('Partition','test','MaxTau',1,'Knockout',1);
verifyError(test_case,@() isymreg_residual_analysis( ...
    isr,'selected',knockout_options), ...
    'ISYMREG:TestResidualKnockoutUnsupported');

wrong_selector = struct('encoded_genes',{{'x1'}},'coefficients',[0;9]);
wrong_model = isymreg_model_to_struct(isr,wrong_selector,false,false,true);
verifyError(test_case,@() isymreg_residual_analysis( ...
    isr,wrong_model,options),'ISYMREG:TestAuditModelMismatch');

end

function test_legacy_test_curve_rejects_nonselected_population(test_case)

isr = isymreg_run(@(state) selection_config(state,0,1,true),53);
isr.pop{1} = {'x1'};
isr.fitness.returnvalues{1} = [0;123];
verifyError(test_case,@() isymreg_compare_error_curves( ...
    isr,1,'test',false,false,false),'ISYMREG:TestAuditModelMismatch');

end

function isr = manual_archive_state

isr = isymreg_defaults();
isr.state.run = 1;
isr.state.count = 1;
isr.state.run_completed = false;
isr.nodes.inputs.num_inp = 1;
isr.nodes.inputs.names = {'x'};
isr.nodes.output.name = 'y';
isr.runcontrol.pop_size = 2;
isr.results.hall_of_fame = struct;
isr.results = rmfield(isr.results,'hall_of_fame');

end

function result = legacy_result(isr,population_index)

result.about = 'Best individual on training data';
result.fitness = isr.fitness.values(population_index);
result.individual = isr.pop{population_index};
result.returnvalues = isr.fitness.returnvalues{population_index};
result.complexity = isymreg_tree_complexity(result.individual);
result.nodecount = isymreg_tree_node_count(result.individual);
result.foundatgen = isr.state.count-1;
result.eval_individual = isymreg_tree_to_eval_string(result.individual,isr);

end

function isr = selection_config(isr,test_offset,runs,with_validation)

x_train = linspace(-1,1,12)';
x_validation = [-0.9;-0.45;0.15;0.7;1.1];
x_test = [-1.2;-0.6;0.3;0.9];
response = @(x) 1+2*x+0.5*x.^2;

isr.userdata.xtrain = x_train;
isr.userdata.ytrain = response(x_train);
if with_validation
    isr.userdata.xval = x_validation;
    isr.userdata.yval = response(x_validation);
else
    isr.userdata.xval = [];
    isr.userdata.yval = [];
end
isr.userdata.xtest = x_test;
isr.userdata.ytest = response(x_test)+test_offset;

if with_validation
    raw_data = [x_train response(x_train);x_validation response(x_validation); ...
        x_test response(x_test)+test_offset];
    train_indices = 1:numel(x_train);
    validation_indices = numel(x_train)+(1:numel(x_validation));
    test_indices = numel(x_train)+numel(x_validation)+(1:numel(x_test));
else
    raw_data = [x_train response(x_train);x_test response(x_test)+test_offset];
    train_indices = 1:numel(x_train);
    validation_indices = [];
    test_indices = numel(x_train)+(1:numel(x_test));
end
isr.userdata.raw_data = raw_data;
isr.userdata.split.indices.train = train_indices;
isr.userdata.split.indices.validation = validation_indices;
isr.userdata.split.indices.test = test_indices;
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.userdata.name = 'selection_test';

isr.nodes.inputs.names = {'x'};
isr.nodes.output.name = 'y';
isr.nodes.functions.name = {'plus','minus','times','square'};
isr.nodes.const.p_ERC = 0.25;
isr.nodes.const.range = [-2 2];
isr.nodes.const.p_int = 0;
isr.genes.max_genes = 2;
isr.treedef.max_depth = 2;
isr.treedef.max_mutate_depth = 2;
isr.runcontrol.pop_size = 8;
isr.runcontrol.num_gen = 1;
isr.runcontrol.runs = runs;
isr.runcontrol.suppressConfig = true;
isr.runcontrol.timeout = Inf;
isr.runcontrol.verbose = 0;
isr.runcontrol.quiet = true;
isr.runcontrol.parallel.enable = false;
isr.runcontrol.parallel.auto = false;
isr.fitness.terminate = false;

end

function isr = holdout_seal_config(isr)

isr = selection_config(isr,0,1,true);
isr.userdata.user_fcn = @verify_sealed_holdout;

end

function isr = search_counter_config(isr)

isr = selection_config(isr,0,1,true);
isr.runcontrol.num_gen = 2;

end

function isr = checkpoint_config(isr)

isr = selection_config(isr,0,1,true);
isr.runcontrol.savefreq = 1;

end

function isr = metadata_mismatch_config(isr)

isr = selection_config(isr,0,2,true);
isr.runcontrol.suppressConfig = false;
isr.userdata.scaler = struct('method','test','offset',[0 0], ...
    'scale',[1 1],'columns',2);
if isfield(isr,'state') && isfield(isr.state,'run') && isr.state.run == 2
    isr.userdata.scaler.scale(1) = 2;
end

end

function [stop,isr] = verify_sealed_holdout(isr)

stop = false;
if isfield(isr.userdata,'xtest') || isfield(isr.userdata,'ytest') || ...
        isfield(isr.userdata,'raw_data')
    error('ISYMREG:TestHoldoutExposed', ...
        'Test holdout data must not be visible during evolution.');
end
isr.state.test_holdout_was_sealed = true;

end

function remove_checkpoint_folder(original_folder,checkpoint_folder)

cd(original_folder);
if exist(checkpoint_folder,'dir')
    rmdir(checkpoint_folder,'s');
end

end
