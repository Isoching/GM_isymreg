function tests = test_isymreg_core

tests = functiontests(localfunctions);

function setupOnce(test_case)

test_case.TestData.original_path = path;
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

function teardownOnce(test_case)

path(test_case.TestData.original_path);

function test_tree_metrics(test_case)

expression = 'times(plus(x1,[2]),x2)';
verifyEqual(test_case,isymreg_tree_node_count(expression),5);
verifyEqual(test_case,isymreg_tree_depth(expression),3);
verifyEqual(test_case,isymreg_tree_complexity(expression),11);

function test_tree_metric_collection(test_case)

expressions = {'plus(x1,[2])','times(plus(x1,[2]),x2)'};
verifyEqual(test_case,isymreg_tree_node_count(expressions),8);
verifyEqual(test_case,isymreg_tree_depth(expressions),3);
verifyEqual(test_case,isymreg_tree_complexity(expressions),16);

function test_two_dimensional_mesh(test_case)

actual = isymreg_create_2d_mesh([1 2],[10;20]);
expected = [1 10;1 20;2 10;2 20];
verifyEqual(test_case,actual,expected);

function test_regression_metrics(test_case)

actual = [1;2;3];
predicted = [1;2;4];
metrics = isymreg_regression_metrics(actual,predicted);
verifyEqual(test_case,metrics.sse,1,'AbsTol',1e-12);
verifyEqual(test_case,metrics.mse,1/3,'AbsTol',1e-12);
verifyEqual(test_case,metrics.rmse,sqrt(1/3),'AbsTol',1e-12);
verifyEqual(test_case,metrics.mae,1/3,'AbsTol',1e-12);
verifyEqual(test_case,metrics.maxe,1,'AbsTol',1e-12);
verifyEqual(test_case,metrics.r2,0.5,'AbsTol',1e-12);

function test_training_scaler_and_split(test_case)

data = [(1:20)' (101:120)'];
split = isymreg_split_data(data,[0.7 0.15 0.15],17);
scaler = isymreg_fit_scaler(split.train);
scaled_train = isymreg_apply_scaler(split.train,scaler);
restored_train = isymreg_inverse_scaler(scaled_train,scaler);
verifySize(test_case,split.train,[14 2]);
verifySize(test_case,split.validation,[3 2]);
verifySize(test_case,split.test,[3 2]);
verifyEqual(test_case,max(abs(scaled_train),[],1),[1 1],'AbsTol',1e-12);
verifyEqual(test_case,restored_train,split.train,'AbsTol',1e-12);

function test_stable_linear_solver(test_case)

x = (1:8)';
design = [ones(size(x)) x 2*x];
response = 3 + 4*x;
coefficients = isymreg_fit_linear_coefficients(design,response,1e-8);
prediction = design * coefficients;
verifyEqual(test_case,prediction,response,'AbsTol',1e-7);
verifyTrue(test_case,all(isfinite(coefficients)));

function test_ridge_solver_matches_augmented_reference(test_case)

design = [ones(80,1) reshape(sin(1:320),80,4)];
response = reshape(cos(1:240),80,3);
lambda = 1e-8;
penalty = eye(size(design,2));
penalty(1,1) = 0;
augmented_design = [design;sqrt(lambda)*penalty];
augmented_response = [response;zeros(size(design,2),size(response,2))];
expected = lsqminnorm(augmented_design,augmented_response);
actual = isymreg_fit_linear_coefficients(design,response,lambda);
verifyEqual(test_case,actual,expected,'AbsTol',1e-12);
verifyEqual(test_case,design*actual,design*expected,'AbsTol',1e-12);

function test_pareto_sort_and_crowding(test_case)

objectives = [1 4; 2 3; 3 2; 4 1; 3 4];
[rank,crowding] = isymreg_pareto_sort(objectives);
verifyEqual(test_case,rank,[1;1;1;1;2]);
verifyTrue(test_case,isinf(crowding(1)));
verifyTrue(test_case,isinf(crowding(4)));
verifyGreaterThan(test_case,crowding(2),0);

function test_protected_nodes(test_case)

values = [-Inf -100 0 100 Inf];
verifyTrue(test_case,all(isfinite(pexp(values))));
verifyTrue(test_case,all(isfinite(psqroot(values))));
verifyTrue(test_case,all(isfinite(plog(values))));

function test_gene_input_scan(test_case)

counts = isymreg_scan_gene_inputs({'plus(x1,x10)','times(x10,x2)'},10);
expected = zeros(1,10);
expected([1 2 10]) = [1 1 2];
verifyEqual(test_case,counts,expected);

function test_harmonic_fitness(test_case)

x = linspace(-pi,pi,61)';
isr.userdata.x = x;
isr.userdata.y = sin(x) + 0.5*cos(2*x);
isr.state.current_individual = 1;
isr.fitness.returnvalues = cell(1,1);
evaluation_strings = {'plus(sin(x1),times([0.5],cos(times([2],x1))))'};
[fitness,isr] = isymreg_harmonic_fitness(evaluation_strings,isr);
verifyEqual(test_case,fitness,0,'AbsTol',1e-12);
verifyEmpty(test_case,isr.fitness.returnvalues{1});

function test_project_sample_surrogate_smoke(test_case)

random_state = rng;
restore_random_state = onCleanup(@() rng(random_state));
isr = isymreg_run(@isymreg_smoke_project_sample_config,42);
model = isymreg_model_to_struct(isr,'selected',false,false,true);
verifyTrue(test_case,isr.state.run_completed);
verifyEqual(test_case,func2str(isr.fitness.fitfun),'isymreg_regression_fitness');
verifyTrue(test_case,model.valid);
verifyTrue(test_case,isfinite(model.train.rmse));
verifyTrue(test_case,isfinite(model.test.rmse));
verifyGreaterThan(test_case,model.train.r2,0);
verifyGreaterThan(test_case,model.test.r2,0);
partitions = isymreg_dataset_partitions(isr);
verifyEqual(test_case,{partitions.key},{'train','validation','test'});
verifyTrue(test_case,all([partitions.available]));
resolved_model = isymreg_resolve_model(isr,'valbest');
[design_matrix,gene_outputs,evaluation_strings] = isymreg_evaluate_genes( ...
    isr,resolved_model.encoded_genes,partitions(3).inputs);
verifyEqual(test_case,design_matrix(:,2:end),gene_outputs,'AbsTol',1e-12);
verifyEqual(test_case,evaluation_strings,resolved_model.evaluation_strings);
verifyEqual(test_case,design_matrix*resolved_model.coefficients, ...
    isymreg_predict(isr,partitions(3).inputs,'valbest',false),'AbsTol',1e-12);
raw_test = isr.userdata.raw_data(isr.userdata.split.indices.test,:);
raw_prediction = isymreg_predict(isr,raw_test(:,1:end-1),'valbest',true);
verifySize(test_case,raw_prediction,[size(raw_test,1) 1]);
verifyTrue(test_case,all(isfinite(raw_prediction)));
report_base = [tempname '_isymreg_report'];
report_file = [report_base '.htm'];
report_cleanup = onCleanup(@() delete_test_report(report_base));
report_data.cross_validation.source = 'isymreg_cross_validate';
report_data.cross_validation.metrics = table([1;1],[1;2],[42;43],[0.7;0.8],[0.8;0.9],[0.9;1.0],[0.8;0.7], ...
    'VariableNames',{'Repeat','Fold','Seed','TrainRMSE','ValidationRMSE','TestRMSE','TestR2'});
report_data.cross_validation.summary.mean_test_rmse = 0.95;
report_data.cross_validation.summary.std_test_rmse = std([0.9 1.0]);
report_data.cross_validation.summary.mean_test_r2 = 0.75;
report_data.cross_validation.summary.std_test_r2 = std([0.8 0.7]);
report_data.cross_validation.options = struct('folds',2,'repeats',1);
report_data.ensemble.source = 'isymreg_train_ensemble';
report_data.ensemble.members = {isr;isr};
report_data.ensemble.selectors = {'valbest';'valbest'};
report_data.uncertainty_confidence = 0.9;
report_data.extrapolation_inputs = raw_test(1,1:end-1);
report_data.extrapolation_inputs(1) = 1.25;
report_data.external_comparison = struct('name','PySR project-sample baseline', ...
    'engine','PySR','status','Not executed in unit test','dataset',isr.userdata.name, ...
    'response',isr.nodes.output.name,'partition','Test','sample_count',size(raw_test,1), ...
    'r2',NaN,'original_rmse',NaN,'normalised_rmse',NaN,'model_scale_rmse',NaN, ...
    'response_range',NaN,'original_mae',NaN,'genes',NaN,'nodes',NaN,'complexity',NaN);
export_files = isymreg_model_report(isr,model,report_base,true,report_data);
report_html = fileread(report_file);
verifyTrue(test_case,export_files.available);
verifyEqual(test_case,numel(export_files.items),8);
verifyTrue(test_case,exist([report_base '_report_data.mat'],'file') == 2);
verifyTrue(test_case,exist([report_base '_report_data.json'],'file') == 2);
verifyTrue(test_case,exist([report_base '_metrics.csv'],'file') == 2);
verifyTrue(test_case,exist([report_base '_raw_data.csv'],'file') == 2);
verifyTrue(test_case,exist([report_base '_sensitivity.csv'],'file') == 2);
verifyTrue(test_case,exist([report_base '_gene_contributions.csv'],'file') == 2);
verifyTrue(test_case,exist([report_base '_cross_validation.csv'],'file') == 2);
verifyTrue(test_case,exist([report_base '_model_comparison.csv'],'file') == 2);
export_payload = load([report_base '_report_data.mat'],'payload');
verifyEqual(test_case,export_payload.payload.title,'ISYMREG Symbolic Surrogate Model Validation Report');
verifyEqual(test_case,numel(export_payload.payload.model_comparison),4);
verifyEqual(test_case,sum([export_payload.payload.sensitivity.RelativeEffectPercent]),100,'AbsTol',1e-9);
verifySubstring(test_case,report_html,'ISYMREG Symbolic Surrogate Model Validation Report');
verifySubstring(test_case,report_html,'Executive overview');
verifySubstring(test_case,report_html,'AUTOMATED FINDINGS');
verifySubstring(test_case,report_html,'Original response scale');
verifySubstring(test_case,report_html,'@media print');
verifySubstring(test_case,report_html,'<svg');
verifySubstring(test_case,report_html,'RESIDUAL DIAGNOSTICS');
verifySubstring(test_case,report_html,'Cross-validation');
verifySubstring(test_case,report_html,'UNCERTAINTY INTERVAL');
verifySubstring(test_case,report_html,'Training range and extrapolation check');
verifySubstring(test_case,report_html,'Output-bound compliance');
verifySubstring(test_case,report_html,'PARETO COMPLEXITY');
verifySubstring(test_case,report_html,'SENSITIVITY ANALYSIS');
verifySubstring(test_case,report_html,'GENE CONTRIBUTION');
verifySubstring(test_case,report_html,'HORIZONTAL COMPARISON');
verifySubstring(test_case,report_html,'REPORT DATA EXPORT');
verifySubstring(test_case,report_html,'Original-scale data table');
verifySubstring(test_case,report_html,'font-family:Arial');
verifySubstring(test_case,report_html,'color:#000');
verifySubstring(test_case,report_html,'90.0%');
verifySubstring(test_case,report_html,'Rows outside training range</span><strong>1</strong>');
verifyFalse(test_case,contains(lower(report_html),'google.visualization'));
verifyFalse(test_case,contains(lower(report_html),'http://'));
verifyFalse(test_case,contains(lower(report_html),'https://'));
verifyFalse(test_case,contains(report_html,fileparts(report_base)));
clear report_cleanup
clear restore_random_state

function test_ensemble_uncertainty(test_case)

options = struct('pop_size',12,'num_gen',1,'runs',1,'timeout',Inf, ...
    'quiet',true,'parallel',false);
ensemble = isymreg_train_ensemble(@isymreg_smoke_project_sample_config,[31 32],options);
raw_data = ensemble.members{1}.userdata.raw_data(1:3,1:end-1);
prediction = isymreg_predict_ensemble(ensemble,raw_data,0.9);
verifySize(test_case,prediction.member_predictions,[3 2]);
verifyTrue(test_case,all(isfinite(prediction.mean)));
verifyGreaterThanOrEqual(test_case,prediction.upper,prediction.lower);

function test_multirun_merge(test_case)

isr = isymreg_run(@isymreg_smoke_multirun_config,42);
verifyEqual(test_case,isr.info.merged,1);
verifyEqual(test_case,isr.runcontrol.pop_size,24);

function test_repeated_cross_validation(test_case)

options = struct('folds',2,'repeats',1,'seed',71,'validation_fraction',0.2, ...
    'pop_size',10,'num_gen',1,'timeout',Inf,'parallel',false);
report = isymreg_cross_validate(@isymreg_smoke_project_sample_config,options);
verifyEqual(test_case,height(report.metrics),2);
verifyTrue(test_case,all(isfinite(report.metrics.TestRMSE)));
verifyTrue(test_case,isfinite(report.summary.mean_test_rmse));

function delete_test_report(report_base)

suffixes = {'.htm','_report_data.mat','_report_data.json','_metrics.csv','_raw_data.csv', ...
    '_sensitivity.csv','_gene_contributions.csv','_cross_validation.csv','_model_comparison.csv'};
for suffix_index = 1:numel(suffixes)
    report_file = [report_base suffixes{suffix_index}];
    if exist(report_file,'file') == 2
        delete(report_file);
    end
end
