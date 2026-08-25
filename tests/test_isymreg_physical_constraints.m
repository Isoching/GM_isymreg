function tests = test_isymreg_physical_constraints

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

function test_dimension_propagation_accepts_consistent_genes(test_case)

isr = configured_isr;
genes = {'plus(x1,x2)','times(x1,x3)','power(x1,[2])', ...
    'sin(rdivide(x1,x2))'};
options = struct('input_dimensions',[1 0;1 0;0 1], ...
    'unknown_policy','error');
[dimensions,violation,diagnostics] = isymreg_analyze_dimensions(isr,genes,options);
verifyEqual(test_case,dimensions,[1 0;1 1;2 0;0 0],'AbsTol',1e-14);
verifyEqual(test_case,violation,0,'AbsTol',1e-14);
verifyEqual(test_case,diagnostics.violation_count,0);

end

function test_dimension_propagation_reports_invalid_operations(test_case)

isr = configured_isr;
genes = {'plus(x1,x3)','sin(x1)','power(x1,x2)'};
options = struct('input_dimensions',[1 0;1 0;0 1], ...
    'unknown_policy','error');
[dimensions,violation,diagnostics] = isymreg_analyze_dimensions(isr,genes,options);
verifyGreaterThan(test_case,violation,0);
verifyTrue(test_case,all(isnan(dimensions(3,:))));
reasons = {diagnostics.events.reason};
verifyTrue(test_case,ismember('additive_dimension_mismatch',reasons));
verifyTrue(test_case,ismember('argument_must_be_dimensionless',reasons));
verifyTrue(test_case,ismember('power_exponent_must_be_constant',reasons));

end

function test_custom_and_unknown_dimension_rules(test_case)

isr = configured_isr;
base_options = struct('input_dimensions',[1 0;1 0;0 1]);
error_options = base_options;
error_options.unknown_policy = 'error';
verifyError(test_case,@() isymreg_analyze_dimensions( ...
    isr,{'erf(x1)'},error_options),'ISYMREG:UnknownDimensionRule');
violation_options = base_options;
violation_options.unknown_policy = 'violation';
[unknown_dimension,unknown_violation] = isymreg_analyze_dimensions( ...
    isr,{'erf(x1)'},violation_options);
verifyTrue(test_case,all(isnan(unknown_dimension)));
verifyEqual(test_case,unknown_violation,1,'AbsTol',1e-14);
ignore_options = base_options;
ignore_options.unknown_policy = 'ignore';
[~,ignored_violation] = isymreg_analyze_dimensions(isr,{'erf(x1)'},ignore_options);
verifyEqual(test_case,ignored_violation,0,'AbsTol',1e-14);
custom_options = base_options;
custom_options.unknown_policy = 'error';
custom_options.custom_rules = struct('erf',@pass_dimension_rule);
[custom_dimension,custom_violation] = isymreg_analyze_dimensions( ...
    isr,{'erf(x1)'},custom_options);
verifyEqual(test_case,custom_dimension,[1 0]);
verifyEqual(test_case,custom_violation,0,'AbsTol',1e-14);

end

function test_explicit_coefficient_dimensions_support_multiple_outputs(test_case)

isr = configured_isr;
coefficient_dimensions = zeros(2,1,2);
coefficient_dimensions(2,1,2) = -1;
options = struct('input_dimensions',1,'output_dimensions',[1;0], ...
    'coefficient_policy','explicit','coefficient_dimensions',coefficient_dimensions, ...
    'coefficients',[0 0;1 2],'unknown_policy','error');
[~,violation,diagnostics] = isymreg_analyze_dimensions(isr,{'x1'},options);
verifyEqual(test_case,violation,0,'AbsTol',1e-14);
verifyTrue(test_case,diagnostics.output_check.enabled);
verifyEqual(test_case,diagnostics.output_check.checked_terms,2);

end

function test_monotonicity_detects_correct_and_wrong_direction(test_case)

isr = configured_isr;
probe_x = linspace(-2,2,41)';
increasing = monotonic_rule(1,1,'increasing',1);
decreasing = monotonic_rule(1,1,'decreasing',1);
[correct_violation,correct_diagnostics] = isymreg_evaluate_monotonicity_constraints( ...
    isr,{'x1'},[0;1],probe_x,struct('constraints',increasing));
[wrong_violation,wrong_diagnostics] = isymreg_evaluate_monotonicity_constraints( ...
    isr,{'x1'},[0;1],probe_x,struct('constraints',decreasing));
verifyEqual(test_case,correct_violation,0,'AbsTol',1e-10);
verifyEqual(test_case,correct_diagnostics.constraints.violation_count,0);
verifyGreaterThan(test_case,wrong_violation,0.99);
verifyEqual(test_case,wrong_diagnostics.constraints.violation_rate,1,'AbsTol',1e-14);

end

function test_linear_conservation_handles_success_and_failure(test_case)

isr = configured_isr;
probe_x = linspace(-1,1,21)';
coefficients = [0 0;1 -1];
valid_law = struct('A',[1 1],'b',0,'scale',1,'name','sum_zero');
invalid_law = struct('A',[1 1],'b',1,'scale',1,'name','sum_one');
[valid_violation,valid_diagnostics] = isymreg_evaluate_conservation_constraints( ...
    isr,{'x1'},coefficients,probe_x,struct('linear',valid_law));
[invalid_violation,invalid_diagnostics] = isymreg_evaluate_conservation_constraints( ...
    isr,{'x1'},coefficients,probe_x,struct('linear',invalid_law));
verifyEqual(test_case,valid_violation,0,'AbsTol',1e-14);
verifyEqual(test_case,valid_diagnostics.linear.equation_count,1);
verifyEqual(test_case,invalid_violation,1,'AbsTol',1e-14);
verifyEqual(test_case,invalid_diagnostics.linear.mean_absolute_residual,1,'AbsTol',1e-14);

end

function test_function_conservation_uses_scaled_residual(test_case)

isr = configured_isr;
probe_x = linspace(-1,1,17)';
valid = struct('residual_function',@(y,x) y(:,1)-x(:,1), ...
    'scale',1,'name','identity');
invalid = struct('residual_function',@(y,x) y(:,1)-x(:,1)+2, ...
    'scale',2,'name','offset');
[valid_violation,~] = isymreg_evaluate_conservation_constraints( ...
    isr,{'x1'},[0;1],probe_x,struct('functions',valid));
[invalid_violation,diagnostics] = isymreg_evaluate_conservation_constraints( ...
    isr,{'x1'},[0;1],probe_x,struct('functions',invalid));
verifyEqual(test_case,valid_violation,0,'AbsTol',1e-14);
verifyEqual(test_case,invalid_violation,1,'AbsTol',1e-14);
verifyEqual(test_case,diagnostics.functional.scale,2);

end

function test_combined_violation_is_weight_normalized(test_case)

isr = configured_isr;
probe_x = [-1;0;1];
dimension_options = struct('input_dimensions',1, ...
    'expected_gene_dimensions',0,'unknown_policy','error');
monotonic_options = struct('constraints',monotonic_rule(1,1,'increasing',1));
conservation_options = struct('linear',struct('A',1,'b',0,'scale',1));
options = struct('probe_x',probe_x,'dimensions',dimension_options, ...
    'monotonicity',monotonic_options,'conservation',conservation_options, ...
    'weights',[2 3 5]);
[violation,diagnostics] = isymreg_evaluate_physical_constraints( ...
    isr,{'x1'},[0;-1],options);
components = diagnostics.component_violations;
expected = (2*components.dimensions+3*components.monotonicity+ ...
    5*components.conservation)/10;
verifyEqual(test_case,violation,expected,'AbsTol',1e-12);
verifyGreaterThan(test_case,components.dimensions,0);
verifyGreaterThan(test_case,components.monotonicity,0);
verifyGreaterThan(test_case,components.conservation,0);

end

function test_constraints_are_isolated_from_validation_and_test_data(test_case)

isr = configured_isr;
isr.userdata.xtrain = linspace(-1,1,31)';
isr.userdata.xval = struct('forbidden',true);
isr.userdata.yval = @forbidden_access;
isr.userdata.xtest = 'must_not_be_read';
isr.userdata.ytest = {NaN};
options.monotonicity = struct('constraints',monotonic_rule(1,1,'increasing',1));
options.conservation = struct('linear',struct('A',1,'b',isr.userdata.xtrain,'scale',1));
[first_violation,first_diagnostics] = isymreg_evaluate_physical_constraints( ...
    isr,{'x1'},[0;1],options);
isr.userdata.xval = rand(100,9);
isr.userdata.yval = rand(100,4);
isr.userdata.xtest = -Inf;
isr.userdata.ytest = complex(1,1);
[second_violation,second_diagnostics] = isymreg_evaluate_physical_constraints( ...
    isr,{'x1'},[0;1],options);
verifyEqual(test_case,first_violation,0,'AbsTol',1e-12);
verifyEqual(test_case,second_violation,first_violation,'AbsTol',1e-14);
verifyEqual(test_case,first_diagnostics.probe_sources.monotonicity,'xtrain');
verifyEqual(test_case,first_diagnostics.probe_sources.conservation,'xtrain');
verifyFalse(test_case,second_diagnostics.data_access.validation_accessed);
verifyFalse(test_case,second_diagnostics.data_access.test_accessed);

end

function test_multioutput_monotonicity_and_conservation(test_case)

isr = configured_isr;
probe_x = linspace(-1,1,29)';
coefficients = [0 0;1 -2];
rules = [monotonic_rule(1,1,'increasing',1) ...
    monotonic_rule(1,2,'decreasing',2)];
options.probe_x = probe_x;
options.monotonicity = struct('constraints',rules);
options.conservation = struct('linear',struct('A',[2 1],'b',0,'scale',1));
[violation,diagnostics] = isymreg_evaluate_physical_constraints( ...
    isr,struct('individual',{{'x1'}},'coefficients',coefficients),[],options);
verifyEqual(test_case,violation,0,'AbsTol',1e-10);
verifyEqual(test_case,diagnostics.components.monotonicity.output_count,2);
verifyEqual(test_case,diagnostics.components.conservation.output_count,2);

end

function test_nonstrict_mode_converts_component_failure_to_infinity(test_case)

isr = configured_isr;
options.strict = false;
options.dimensions = struct('input_dimensions',[1 0;1 0;0 1], ...
    'unknown_policy','error');
[violation,diagnostics] = isymreg_evaluate_physical_constraints( ...
    isr,{'erf(x1)'},[0;1],options);
verifyEqual(test_case,violation,Inf);
verifyTrue(test_case,diagnostics.components.dimensions.failed);
verifyEqual(test_case,diagnostics.components.dimensions.error_identifier, ...
    'ISYMREG:UnknownDimensionRule');

end

function test_apply_physical_constraints_writes_population_violations(test_case)

isr = integrated_constraint_state([1 -1],[0 0.5]);
isr.fitness.physical.monotonicity.enable = true;
isr.fitness.physical.monotonicity.constraints = ...
    monotonic_rule(1,1,'increasing',1);
isr = isymreg_apply_physical_constraints(isr);
verifySize(test_case,isr.fitness.constraint_violation,[2 1]);
verifySize(test_case,isr.fitness.physical_violation,[2 1]);
verifySize(test_case,isr.fitness.output_bound_violation,[2 1]);
verifyEqual(test_case,isr.fitness.physical_violation(1),0,'AbsTol',1e-9);
verifyGreaterThan(test_case,isr.fitness.physical_violation(2),0.99);
verifyGreaterThan(test_case,isr.fitness.output_bound_violation,0);
expected = (isr.fitness.physical_violation+ ...
    isr.fitness.output_bound_violation)/2;
verifyEqual(test_case,isr.fitness.constraint_violation,expected,'AbsTol',1e-12);
verifyEqual(test_case, ...
    isr.fitness.physical_diagnostics{2}.physical.component_violations.monotonicity, ...
    isr.fitness.physical_violation(2),'AbsTol',1e-12);
verifyEqual(test_case,isr.fitness.physical_diagnostics{1}.output_bounds.violation, ...
    isr.fitness.output_bound_violation(1),'AbsTol',1e-12);
verifyEqual(test_case,isr.results.physical_constraints.latest.finite_count,2);

end

function test_hall_of_fame_persists_constraint_and_physical_data(test_case)

isr = integrated_constraint_state([1 -1],[0 0.5]);
isr.fitness.physical.monotonicity.enable = true;
isr.fitness.physical.monotonicity.constraints = ...
    monotonic_rule(1,1,'increasing',1);
isr = isymreg_apply_physical_constraints(isr);
isr.results.best = population_result(isr,1);
isr = isymreg_update_hall_of_fame(isr);
entries = isr.results.hall_of_fame.entries;
verifyEqual(test_case,numel(entries),2);
verifyEqual(test_case,reshape([entries.constraint_violation],[],1), ...
    isr.fitness.constraint_violation,'AbsTol',1e-12);
verifyEqual(test_case,entries(1).physical,isr.fitness.physical_diagnostics{1});
verifyEqual(test_case,entries(2).physical,isr.fitness.physical_diagnostics{2});
verifyTrue(test_case,isfield(entries(2).physical,'physical'));
verifyTrue(test_case,isfield(entries(2).physical,'output_bounds'));
verifyFalse(test_case,entries(2).physical.failed);

end

function test_final_selection_excludes_better_infeasible_candidate(test_case)

isr = integrated_constraint_state([1 0.9],[-0.9 0.9]);
isr = archive_integrated_population(isr);
entries = isr.results.hall_of_fame.entries;
first_validation = isymreg_evaluate_partition( ...
    isr,entries(1).model,'validation','analysis');
second_validation = isymreg_evaluate_partition( ...
    isr,entries(2).model,'validation','analysis');
verifyLessThan(test_case,entries(1).training_fitness,entries(2).training_fitness);
verifyLessThan(test_case,first_validation.metrics.rmse,second_validation.metrics.rmse);
verifyGreaterThan(test_case,entries(1).constraint_violation,0);
verifyEqual(test_case,entries(2).constraint_violation,0,'AbsTol',1e-14);
expected_signature = entries(2).signature;
isr = isymreg_finalize_model_selection(isr);
verifyEqual(test_case,isr.results.selected.signature,expected_signature);
verifyEqual(test_case,isr.results.selection.constraint_status,'feasible_only');
verifyEqual(test_case,isr.results.selection.feasible_candidate_count,1);
verifyEqual(test_case,isr.results.selection.valid_validation_count,1);
verifyEqual(test_case,isr.results.selected.constraint_violation,0,'AbsTol',1e-14);
verifyEqual(test_case,isr.results.selected.physical,entries(2).physical);

end

function test_final_selection_uses_minimum_violation_when_none_feasible(test_case)

isr = integrated_constraint_state([1 0.9],[-0.5 0.5]);
isr = archive_integrated_population(isr);
entries = isr.results.hall_of_fame.entries;
verifyGreaterThan(test_case,min([entries.constraint_violation]),0);
verifyLessThan(test_case,entries(1).training_fitness,entries(2).training_fitness);
verifyGreaterThan(test_case,entries(1).constraint_violation, ...
    entries(2).constraint_violation);
expected_signature = entries(2).signature;
expected_violation = entries(2).constraint_violation;
isr = isymreg_finalize_model_selection(isr);
verifyEqual(test_case,isr.results.selection.constraint_status, ...
    'minimum_violation_fallback');
verifyEqual(test_case,isr.results.selection.feasible_candidate_count,0);
verifyEqual(test_case,isr.results.selection.valid_validation_count,1);
verifyEqual(test_case,isr.results.selected.signature,expected_signature);
verifyEqual(test_case,isr.results.selected.constraint_violation, ...
    expected_violation,'AbsTol',1e-14);

end

function rule = monotonic_rule(input_index,output_index,direction,scale)

rule = struct('input_index',input_index,'output_index',output_index, ...
    'direction',direction,'scale',scale);

end

function [dimension,violation,reason] = pass_dimension_rule(child_dimensions,node)

dimension = child_dimensions(1,:);
violation = 0;
reason = [node.name '_pass'];

end

function forbidden_access(varargin)

error('ISYMREG:ForbiddenDataAccess','Validation data were accessed.');

end

function isr = integrated_constraint_state(slopes,output_bounds)

registry_state = configured_isr;
isr = isymreg_defaults();
isr.nodes.functions = registry_state.nodes.functions;
isr.nodes.adf = registry_state.nodes.adf;
isr.nodes.inputs.num_inp = 1;
isr.nodes.inputs.names = {'x'};
isr.nodes.output.name = 'y';
isr.runcontrol.usecache = false;
isr.runcontrol.pop_size = numel(slopes);
isr.state.run = 1;
isr.state.count = 2;
isr.state.run_completed = false;
isr.results = struct;
isr.userdata.xtrain = [-1;-0.5;0;0.5;1];
isr.userdata.ytrain = isr.userdata.xtrain;
isr.userdata.xval = [-1;-0.25;0.25;1];
isr.userdata.yval = isr.userdata.xval;
isr.userdata.xtest = [];
isr.userdata.ytest = [];
isr.pop = repmat({{'x1'}},numel(slopes),1);
isr.fitness.returnvalues = arrayfun( ...
    @(slope) [0;slope],reshape(slopes,[],1),'UniformOutput',false);
isr.fitness.values = sqrt(mean( ...
    (isr.userdata.ytrain-isr.userdata.xtrain*reshape(slopes,1,[])).^2,1))';
isr.fitness.constraints.output_bounds = output_bounds;
isr.fitness.physical.enable = true;
isr.fitness.physical.strict = true;
isr.fitness.physical.dimensions.enable = false;
isr.fitness.physical.monotonicity.enable = false;
isr.fitness.physical.conservation.enable = false;
isr.fitness.physical.output_bounds.enable = true;
isr.fitness.physical.output_bounds.scale = 1;
isr.fitness.physical.weights.dimensions = 1;
isr.fitness.physical.weights.monotonicity = 1;
isr.fitness.physical.weights.conservation = 1;
isr.fitness.physical.weights.output_bounds = 1;

end

function isr = archive_integrated_population(isr)

isr = isymreg_apply_physical_constraints(isr);
isr.results.best = population_result(isr,1);
isr = isymreg_update_hall_of_fame(isr);

end

function result = population_result(isr,population_index)

result = struct;
result.about = 'Training result';
result.fitness = isr.fitness.values(population_index);
result.individual = isr.pop{population_index};
result.returnvalues = isr.fitness.returnvalues{population_index};
result.complexity = isymreg_tree_complexity(result.individual);
result.nodecount = isymreg_tree_node_count(result.individual);
result.foundatgen = isr.state.count-1;
result.eval_individual = isymreg_tree_to_eval_string(result.individual,isr);

end

function isr = configured_isr

names = {'plus','minus','times','rdivide','power','sin','exp','log', ...
    'square','cube','psqroot','add3','mult3','erf'};
arities = [2 2 2 2 2 1 1 1 1 1 1 3 3 1];
identifiers = setdiff('a':'z','eijx','stable');
isr.nodes.functions.name = names;
isr.nodes.functions.arity = arities;
isr.nodes.functions.active = true(1,numel(names));
isr.nodes.functions.num_active = numel(names);
isr.nodes.functions.afid = identifiers(1:numel(names));
isr.nodes.functions.active_name_UC = cellfun(@upper,names,'UniformOutput',false);
isr.nodes.functions.pure = true(1,numel(names));
isr.nodes.adf.use = false;
isr.nodes.adf.name = {};
isr.nodes.adf.expr = {};
isr.nodes.adf.active = [];
isr.runcontrol.usecache = false;
isr.userdata.xtrain = linspace(-1,1,21)';

end
