function tests = test_isymreg_refinement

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

function test_candidate_score_training_only_multioutput(test_case)

x = linspace(-1,1,31)';
y = [1+2*x -3+4*x];
isr = refinement_configuration(x,y);
isr.userdata.xval = NaN;
isr.userdata.yval = NaN;
isr.userdata.xtest = NaN;
isr.userdata.ytest = NaN;
score = isymreg_score_regression_candidate(isr,{'x1'});
verifyTrue(test_case,score.valid);
verifySize(test_case,score.coefficients,[2 2]);
verifySize(test_case,score.prediction,size(y));
verifyLessThan(test_case,max(abs(score.prediction(:)-y(:))),1e-9);
verifyEqual(test_case,score.active_gene_mask,true);

end

function test_sparse_coefficients_use_group_contribution(test_case)

x = linspace(-1,1,51)';
irrelevant = x.^2-mean(x.^2);
design = [ones(size(x)) x irrelevant];
response = [2+3*x -1+4*x];
options = struct('lambda',1e-12,'contribution_threshold',0.05, ...
    'minimum_genes',1,'max_iterations',6,'output_weights',[0.25 0.75]);
[coefficients,active_mask,diagnostics] = ...
    isymreg_fit_sparse_coefficients(design,response,options);
verifyEqual(test_case,active_mask,[true;false]);
verifySize(test_case,coefficients,[3 2]);
verifyEqual(test_case,coefficients(3,:),[0 0]);
verifyLessThan(test_case,max(diagnostics.rmse_per_output),1e-9);
verifyEqual(test_case,diagnostics.active_gene_count,1);

end

function test_sparse_fit_always_retains_one_gene(test_case)

x = linspace(-1,1,31)';
design = [ones(size(x)) x x.^2];
response = ones(size(x));
options = struct('contribution_threshold',0.5,'minimum_genes',1);
[~,active_mask] = isymreg_fit_sparse_coefficients(design,response,options);
verifyEqual(test_case,sum(active_mask),1);

end

function test_sparse_gene_prune_removes_gene_and_refits_multiple_outputs(test_case)

x = linspace(-1,1,51)';
response = [2+3*x -1+4*x];
isr = refinement_configuration(x,response);
individual = {'x1','square(x1)'};
options = struct('lambda',1e-12,'contribution_threshold',0.05, ...
    'minimum_genes',1,'max_iterations',6,'output_weights',[0.5 0.5]);
[pruned,coefficients,active_mask,diagnostics] = ...
    isymreg_sparse_gene_prune(isr,individual,options);
verifyEqual(test_case,pruned,{'x1'});
verifyEqual(test_case,active_mask,[true;false]);
verifySize(test_case,coefficients,[2 2]);
verifyTrue(test_case,diagnostics.refitted);
verifyLessThan(test_case,max(diagnostics.final_score.rmse_per_output),1e-9);

end

function test_tree_constant_optimization_reduces_training_error(test_case)

x = linspace(-1.25,1.25,81)';
response = sin(2.2*x);
isr = refinement_configuration(x,response);
individual = {'sin(times([1.4],x1))'};
options = struct('bounds',[0.5 3],'max_iterations',100, ...
    'max_function_evaluations',800,'tolerance',1e-9,'minimum_improvement',1e-8);
[optimized,score,diagnostics] = ...
    isymreg_optimize_tree_constants(isr,individual,options);
verifyTrue(test_case,diagnostics.accepted);
verifyGreaterThan(test_case,diagnostics.improvement,0.1);
verifyLessThan(test_case,score.aggregate_rmse,1e-4);
verifyNotEqual(test_case,optimized,individual);
verifyEqual(test_case,diagnostics.constant_count,1);
verifyEqual(test_case,diagnostics.final_constants,2.2,'AbsTol',1e-3);

end

function test_constant_locator_numeric_formats(test_case)

x = linspace(-1,1,21)';
response = x;
isr = refinement_configuration(x,response);
individual = {'plus(times([-1.2e-3],x1),[.5])'};
options = struct('bounds',[-2 2],'max_iterations',2,'max_function_evaluations',8);
[~,~,diagnostics] = isymreg_optimize_tree_constants(isr,individual,options);
verifyEqual(test_case,diagnostics.constant_count,2);
verifyEqual(test_case,diagnostics.initial_constants,[-1.2e-3;0.5],'AbsTol',1e-15);

end

function test_refinement_coordinator_accepts_candidate_records(test_case)

x = linspace(-1,1,51)';
response = [2+3*x -1+4*x];
isr = refinement_configuration(x,response);
records = struct('individual',{{'x1','square(x1)'}},'tag','candidate_a');
options.constants = struct('enable',false);
options.pruning = struct('enable',true,'lambda',1e-12, ...
    'contribution_threshold',0.05,'minimum_genes',1,'max_iterations',6, ...
    'output_weights',[0.5 0.5]);
[records,summary] = isymreg_refine_population(isr,records,options);
verifyEqual(test_case,records.individual,{'x1'});
verifyEqual(test_case,records.tag,'candidate_a');
verifySize(test_case,records.coefficients,[2 2]);
verifyTrue(test_case,records.refinement.changed);
verifyFalse(test_case,records.refinement.failed);
verifyEqual(test_case,summary.pruned_count,1);
verifyEqual(test_case,summary.total_removed_genes,1);

end

function test_population_refinement_updates_state(test_case)

x = linspace(-1,1,51)';
response = 2+3*x;
isr = refinement_configuration(x,response);
isr.runcontrol.pop_size = 2;
isr.state.count = 1;
isr.results = struct;
isr.pop = {{'x1','square(x1)'};{'square(x1)'}};
first_score = isymreg_score_regression_candidate(isr,isr.pop{1});
second_score = isymreg_score_regression_candidate(isr,isr.pop{2});
isr.fitness.values = [first_score.objective;second_score.objective];
isr.fitness.complexity = [first_score.complexity;second_score.complexity];
isr.fitness.returnvalues = {first_score.coefficients;second_score.coefficients};
isr.evolution.refinement.enable = true;
isr.evolution.refinement.fraction = 0.5;
isr.evolution.refinement.minimum_candidates = 1;
isr.evolution.refinement.maximum_candidates = 1;
isr.evolution.refinement.constants.enable = false;
isr.evolution.refinement.pruning.enable = true;
isr.evolution.refinement.pruning.contribution_threshold = 0.05;
isr = isymreg_apply_population_refinement(isr);
verifyEqual(test_case,isr.pop{1},{'x1'});
verifySize(test_case,isr.fitness.returnvalues{1},[2 1]);
verifyLessThanOrEqual(test_case,isr.fitness.values(1),first_score.objective+1e-12);
verifyEqual(test_case,isr.state.refinement.accepted_count,1);
verifyEqual(test_case,isr.state.refinement.removed_gene_count,1);

end

function isr = refinement_configuration(inputs,response)

isr = isymreg_defaults;
isr.userdata.xtrain = inputs;
isr.userdata.ytrain = response;
isr.fitness.regression.lambda = 1e-12;
isr.fitness.constraints.output_bounds = [-Inf Inf];
isr.fitness.constraints.penalty_weight = 0;
isr.nodes.const.range = [-10 10];
isr.nodes.functions.name = {'times','plus','sin','square'};
isr.nodes.functions.arity = [2 2 1 1];
isr.nodes.functions.active = true(1,4);

end
