function tests = test_isymreg_multioutput_active_learning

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

function test_dataset_partitions_support_multioutput_and_legacy_vectors(test_case)

isr = isymreg_defaults;
isr.userdata.xtrain = [1 2];
isr.userdata.ytrain = [3 4];
isr.userdata.xval = [2 3;4 5];
isr.userdata.yval = [6 7;8 9];
isr.userdata.xtest = [6 7];
isr.userdata.ytest = 10;
partitions = isymreg_dataset_partitions(isr);
verifyTrue(test_case,partitions(1).available);
verifySize(test_case,partitions(1).response,[1 2]);
verifyEqual(test_case,partitions(1).output_count,2);
verifyFalse(test_case,partitions(3).available);
verifySubstring(test_case,partitions(3).message,'response column count');

isr.userdata.xtrain = (1:4)';
isr.userdata.ytrain = [2 4 6 8];
isr.userdata.xval = [];
isr.userdata.yval = [];
isr.userdata.xtest = [];
isr.userdata.ytest = [];
partitions = isymreg_dataset_partitions(isr);
verifySize(test_case,partitions(1).response,[4 1]);
verifyEqual(test_case,partitions(1).response,[2;4;6;8]);

end

function test_linear_fit_and_metrics_keep_single_output_compatibility(test_case)

x = (-2:2)';
design = [ones(size(x)) x x.^2];
coefficients = [1 -2;2 0.5;-0.25 3];
response = design*coefficients;
fitted = isymreg_fit_linear_coefficients(design,response,0);
verifySize(test_case,fitted,[3 2]);
verifyEqual(test_case,design*fitted,response,'AbsTol',1e-11);

single_actual = [1;2;3];
single_predicted = [1;2;4];
single_metrics = isymreg_regression_metrics(single_actual,single_predicted);
verifyEqual(test_case,single_metrics.sse,1,'AbsTol',1e-12);
verifyEqual(test_case,single_metrics.rmse,sqrt(1/3),'AbsTol',1e-12);
verifySize(test_case,single_metrics.err,[3 1]);
verifyEqual(test_case,single_metrics.output_count,1);

actual = zeros(3,2);
predicted = repmat([2 4],3,1);
options = struct('output_count',2,'output_weights',[0.8 0.2], ...
    'output_scale',[2 4],'output_names',{{'first','second'}});
metrics = isymreg_regression_metrics(actual,predicted,options);
verifyEqual(test_case,metrics.per_output.rmse,[2 4],'AbsTol',1e-12);
verifyEqual(test_case,metrics.rmse,1,'AbsTol',1e-12);
verifyEqual(test_case,metrics.output_names,{'first','second'});

one_sample = isymreg_regression_metrics([1 2],[2 4],options);
verifySize(test_case,one_sample.err,[1 2]);
verifyError(test_case,@() isymreg_regression_metrics([1;NaN],[1;2]), ...
    'ISYMREG:InvalidRegressionMetrics');

end

function test_population_fitness_shared_genes_matrix_coefficients(test_case)

x = linspace(-1,1,31)';
design = [ones(size(x)) x x.^2];
expected_coefficients = [1 -2;2 0.5;-0.25 3];
isr = regression_configuration(x,design*expected_coefficients);
[fitness,isr,coefficients,prediction,~,~,~,r2,~,~,design_train] = ...
    isymreg_regression_fitness({'x1','square(x1)'},isr);
verifyLessThan(test_case,fitness,1e-10);
verifySize(test_case,coefficients,[3 2]);
verifyEqual(test_case,design_train,design,'AbsTol',1e-12);
verifyEqual(test_case,prediction,design*coefficients,'AbsTol',1e-12);
verifyGreaterThan(test_case,r2,1-1e-10);
verifySize(test_case,isr.fitness.returnvalues{1},[3 2]);

weighted = regression_configuration(x,[x x.^2]);
weighted.fitness.regression.output_weights = [1 0];
[first_fitness,~] = isymreg_regression_fitness({'x1'},weighted);
weighted.fitness.regression.output_weights = [0 1];
[second_fitness,~] = isymreg_regression_fitness({'x1'},weighted);
verifyLessThan(test_case,first_fitness,1e-10);
verifyGreaterThan(test_case,second_fitness,0.1);

end

function test_resolver_predict_and_model_struct_support_multioutput(test_case)

x = linspace(-1,1,11)';
design = [ones(size(x)) x x.^2];
coefficients = [1 -2;2 0.5;-0.25 3];
isr = regression_configuration(x,design*coefficients);
isr.userdata.xtest = [-0.75;0.75];
isr.userdata.ytest = [ones(2,1) isr.userdata.xtest];
isr.results.selection.locked = false;
selector = struct('encoded_genes',{{'x1','square(x1)'}}, ...
    'coefficients',coefficients,'output_names',{{'force','energy'}}, ...
    'constraint_violation',0.125, ...
    'physical',struct('feasible',false,'reason','test_fixture'));

resolved = isymreg_resolve_model(isr,selector);
verifyEqual(test_case,resolved.output_count,2);
verifyEqual(test_case,resolved.output_names,{'force','energy'});
verifyEqual(test_case,resolved.constraint_violation,0.125);
verifyEqual(test_case,resolved.physical.reason,'test_fixture');
[prediction,returned_design,returned_model] = ...
    isymreg_predict(isr,x,selector,false);
verifyEqual(test_case,prediction,design*coefficients,'AbsTol',1e-12);
verifyEqual(test_case,returned_design,design,'AbsTol',1e-12);
verifyEqual(test_case,returned_model.physical.reason,'test_fixture');

model = isymreg_model_to_struct(isr,selector,false,false,true);
verifyTrue(test_case,model.valid);
verifyEqual(test_case,model.numOutputs,2);
verifySize(test_case,model.genes.geneWeights,[3 2]);
verifySize(test_case,model.train.ypred,[11 2]);
verifySize(test_case,model.train.ypred_genes,[11 3 2]);
reconstructed = squeeze(sum(model.train.ypred_genes,2));
verifyEqual(test_case,reconstructed,model.train.ypred,'AbsTol',1e-12);
verifyEqual(test_case,model.train.datapoints,11);
verifyTrue(test_case,model.test.warning);
verifyEmpty(test_case,model.test.ypred);
verifyError(test_case,@() isymreg_build_report_data( ...
    isr,model,'multi_output',struct),'ISYMREG:MultiOutputReportUnsupported');

isr = attach_test_audit(isr,selector);
isr.userdata.ytest = isr.userdata.ytest+1000;
unlocked_model = isymreg_model_to_struct(isr,selector,false,false,true);
verifySize(test_case,unlocked_model.test.ypred,[2 2]);
expected_test_prediction = [ones(2,1) isr.userdata.xtest isr.userdata.xtest.^2]*coefficients;
verifyEqual(test_case,unlocked_model.test.ypred,expected_test_prediction,'AbsTol',1e-12);

end

function test_raw_scale_prediction_uses_one_response_column_per_output(test_case)

raw_x = [-2;0;2];
raw_y = [4+2*raw_x 10-3*raw_x];
scaler = isymreg_fit_scaler([raw_x raw_y]);
model_x = isymreg_apply_scaler(raw_x,scaler,1);
model_y = isymreg_apply_scaler(raw_y,scaler,2:3);
coefficients = isymreg_fit_linear_coefficients( ...
    [ones(size(model_x)) model_x],model_y,0);
isr = regression_configuration(model_x,model_y);
isr.userdata.scaler = scaler;
selector = struct('encoded_genes',{{'x1'}},'coefficients',coefficients, ...
    'output_names',{{'first','second'}});
prediction = isymreg_predict(isr,raw_x,selector,true);
verifyEqual(test_case,prediction,raw_y,'AbsTol',1e-11);
isr.results.selected = selected_result({'x1'},coefficients);
options = struct('input_scale','raw','batch_size',1, ...
    'disagreement_weight',0,'novelty_weight',1,'diversity_weight',0);
active = isymreg_select_active_samples(isr,[-4;4],options);
verifyEqual(test_case,size(active.committee_prediction_tensor,1),2);
verifyEqual(test_case,size(active.committee_prediction_tensor,2),2);
verifyEqual(test_case,size(active.committee_prediction_tensor,3),1);
verifyEqual(test_case,active.mean_prediction, ...
    [4+2*[-4;4] 10-3*[-4;4]],'AbsTol',1e-11);
verifyEqual(test_case,active.output_scale,scaler.scale(2:3),'AbsTol',0);
verifyTrue(test_case,active.diagnostics.degraded);

end

function test_compute_fit_and_model_conversion_lock_test_partition(test_case)

x = linspace(-1,1,13)';
coefficients = [1 -2;2 0.5];
response = [ones(size(x)) x]*coefficients;
isr = regression_configuration(x,response);
isr.userdata.xval = x+0.1;
isr.userdata.yval = [ones(size(x)) x+0.1]*coefficients;
isr.userdata.xtest = x+0.2;
isr.userdata.ytest = [ones(size(x)) x+0.2]*coefficients;
isr.state.run_completed = true;
isr.fitness.returnvalues{1} = coefficients;
isr.results.selection.locked = false;
[~,~,~,~,fitness_test,prediction_test] = ...
    isymreg_regression_fitness({'x1'},isr);
verifyEmpty(test_case,fitness_test);
verifyEmpty(test_case,prediction_test);

selector = struct('encoded_genes',{{'x1'}},'coefficients',coefficients, ...
    'output_names',{{'first','second'}});
isr = attach_test_audit(isr,selector);
stored_prediction = isr.results.test_audit.prediction;
isr.userdata.ytest = isr.userdata.ytest+1000;
[~,~,~,~,fitness_test,prediction_test] = ...
    isymreg_regression_fitness({'x1'},isr);
verifyLessThan(test_case,fitness_test,1e-10);
verifySize(test_case,prediction_test,[13 2]);
verifyEqual(test_case,prediction_test,stored_prediction,'AbsTol',0);

end

function test_active_ensemble_returns_tensor_and_diverse_batch(test_case)

training = [-0.1;0;0.1];
first = regression_configuration(training,[training 2*training]);
second = regression_configuration(training,[training 2*training]);
first.results.selected = selected_result({'x1'},[0 0;1 2]);
second.results.selected = selected_result({'x1'},[0 0;2 1]);
first.userdata.yval = [NaN NaN];
first.userdata.ytest = [Inf Inf];
second.userdata.yval = [-Inf NaN];
second.userdata.ytest = [NaN Inf];
ensemble = struct('members',{{first,second}}, ...
    'selectors',{{'selected','selected'}});
candidate_inputs = [-2;-1;0;1;2];
options = struct('batch_size',2,'output_weights',[0.5 0.5], ...
    'output_scale',[1 2],'disagreement_weight',0.7, ...
    'novelty_weight',0,'diversity_weight',0.3);
result = isymreg_select_active_samples(ensemble,candidate_inputs,options);

verifySize(test_case,result.committee_prediction_tensor,[5 2 2]);
verifySize(test_case,result.mean_prediction,[5 2]);
verifySize(test_case,result.standard_deviation,[5 2]);
verifyEqual(test_case,result.selected_indices,[1;5]);
verifyEqual(test_case,result.excluded_training_indices,3);
verifyFalse(test_case,result.diagnostics.degraded);
verifyFalse(test_case,result.diagnostics.validation_response_accessed);
verifyFalse(test_case,result.diagnostics.test_response_accessed);
verifyFalse(test_case,result.oracle_called);

end

function test_active_hall_of_fame_filters_infeasible_models(test_case)

training = [-0.2;0;0.2];
isr = regression_configuration(training,[training 2*training]);
feasible_model = struct('encoded_genes',{{'x1'}}, ...
    'coefficients',[0 0;1 2],'output_names',{{'first','second'}});
infeasible_model = struct('encoded_genes',{{'x1'}}, ...
    'coefficients',[0 0;8 -4],'output_names',{{'first','second'}});
entries(1) = hall_of_fame_entry(feasible_model,0);
entries(2) = hall_of_fame_entry(infeasible_model,10);
isr.results.hall_of_fame.entries = entries;
candidate_inputs = [-2;-1;1;2];
options = struct('batch_size',2,'disagreement_weight',0, ...
    'novelty_weight',0.5,'diversity_weight',0.5);
first = isymreg_select_active_samples(isr,candidate_inputs,options);
isr.userdata.yval = rand(17,4);
isr.userdata.ytest = rand(3,7);
second = isymreg_select_active_samples(isr,candidate_inputs,options);
direct_options = options;
direct_options.base_isr = isr;
direct = isymreg_select_active_samples( ...
    isr.results.hall_of_fame,candidate_inputs,direct_options);

verifyEqual(test_case,size(first.committee_prediction_tensor,3),1);
verifyEqual(test_case,first.diagnostics.excluded_infeasible_count,1);
verifyTrue(test_case,first.diagnostics.degraded);
verifyEqual(test_case,first.disagreement,zeros(4,1));
verifyEqual(test_case,first.selected_indices,[1;4]);
verifyEqual(test_case,first.selected_indices,second.selected_indices);
verifyEqual(test_case,first.committee_prediction_tensor, ...
    second.committee_prediction_tensor,'AbsTol',0);
verifyEqual(test_case,direct.selected_indices,first.selected_indices);
verifyEqual(test_case,direct.diagnostics.source_type,'hall_of_fame');

end

function isr = regression_configuration(inputs,response)

isr = isymreg_defaults;
isr.userdata.xtrain = inputs;
isr.userdata.ytrain = response;
isr.userdata.xval = [];
isr.userdata.yval = [];
isr.userdata.xtest = [];
isr.userdata.ytest = [];
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.userdata.bootSample = false;
isr.userdata.output_names = {'first','second'};
isr.nodes.inputs.num_inp = size(inputs,2);
isr.nodes.inputs.names = arrayfun(@(index) ['x' num2str(index)], ...
    1:size(inputs,2),'UniformOutput',false);
isr.nodes.output.name = 'response';
isr.nodes.output.names = {'first','second'};
isr.nodes.functions.name = {'square'};
isr.nodes.functions.arity = 1;
isr.nodes.functions.active = true;
isr.nodes.functions.num_active = 1;
isr.nodes.functions.afid = 'a';
isr.nodes.functions.active_name_UC = {'SQUARE'};
isr.fitness.regression.lambda = 0;
isr.fitness.regression.output_weights = ones(1,size(response,2))/size(response,2);
isr.fitness.regression.output_scale = ones(1,size(response,2));
isr.fitness.regression.output_names = isr.userdata.output_names;
isr.fitness.returnvalues = cell(1,1);
isr.state.current_individual = 1;
isr.state.run_completed = false;
isr.state.force_compute_theta = false;
isr.results = struct;

end

function result = selected_result(individual,coefficients)

result = struct('individual',{individual},'returnvalues',coefficients, ...
    'constraint_violation',0,'physical',struct('feasible',true));

end

function entry = hall_of_fame_entry(model,violation)

entry = struct('model',model,'constraint_violation',violation);

end

function isr = attach_test_audit(isr,selector)

model = isymreg_resolve_model(isr,selector);
partitions = isymreg_dataset_partitions(isr);
[design_matrix,gene_outputs] = isymreg_evaluate_genes( ...
    isr,model.evaluation_strings,partitions(3).inputs, ...
    struct('partition','test','expression_format','decoded'));
prediction = design_matrix*model.coefficients;
options = isymreg_regression_output_options(isr,size(prediction,2));
metrics = isymreg_regression_metrics(partitions(3).response,prediction,options);
signature = isymreg_model_signature(model.encoded_genes,model.coefficients,isr);
isr.results.selection = struct('locked',true);
isr.results.selected = selected_result( ...
    model.encoded_genes,model.coefficients);
isr.results.selected.signature = signature;
isr.results.test_audit = struct('schema_version',1,'available',true,'message','', ...
    'model_signature',signature,'evaluation_count',1,'metrics',metrics, ...
    'full_metrics',metrics,'prediction',prediction, ...
    'design_matrix',design_matrix,'gene_outputs',gene_outputs, ...
    'inputs',partitions(3).inputs,'response',partitions(3).response, ...
    'dataset_signature',struct( ...
    'inputs',isymreg_hash_numeric_data(partitions(3).inputs), ...
    'response',isymreg_hash_numeric_data(partitions(3).response)), ...
    'output_options',options,'scaler',struct);

end
