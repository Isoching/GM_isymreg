function tests = test_isymreg_constraint_termination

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

function test_infeasible_population_cannot_trigger_fitness_termination(test_case)

isr = statistical_state([0;0.01],[1;0.2],[1;2]);
isr.selection.environmental.feasibility_tolerance = 0.1;
isr.fitness.terminate_value = 0.1;
isr = isymreg_update_statistics(isr);
verifyEqual(test_case,isr.results.best.fitness,0,'AbsTol',1e-14);
verifyEqual(test_case,isr.results.best.constraint_violation,1,'AbsTol',1e-14);
verifyFalse(test_case,isr.results.feasible_best.available);
isr = isymreg_check_termination(isr);
verifyFalse(test_case,isr.state.terminate);

end


function test_feasible_best_controls_termination_and_complexity_tiebreak(test_case)

isr = statistical_state([0;0.2;0.2],[1;0;0],[1;4;2]);
isr.pop = {{'x1'};{'plus(x1,x1)'};{'x2'}};
isr.fitness.returnvalues = {[0;1];[0;1];[0;1]};
isr.fitness.terminate_value = 0.2;
isr = isymreg_update_statistics(isr);
verifyEqual(test_case,isr.state.best.index,1);
verifyEqual(test_case,isr.results.best.fitness,0,'AbsTol',1e-14);
verifyTrue(test_case,isr.results.feasible_best.available);
verifyEqual(test_case,isr.state.feasible_best.index,3);
verifyEqual(test_case,isr.results.feasible_best.individual,{'x2'});
verifyEqual(test_case,isr.results.feasible_best.constraint_violation,0, ...
    'AbsTol',1e-14);
isr = isymreg_check_termination(isr);
verifyTrue(test_case,isr.state.terminate);

end

function test_unconstrained_termination_remains_compatible(test_case)

isr = statistical_state([0.05;0.2],[0;0],[1;2]);
isr.fitness = rmfield(isr.fitness,'constraint_violation');
isr.fitness.terminate_value = 0.1;
isr = isymreg_update_statistics(isr);
isr = isymreg_check_termination(isr);
verifyTrue(test_case,isr.state.terminate);
verifyTrue(test_case,isr.results.feasible_best.available);
verifyEqual(test_case,isr.results.feasible_best.fitness,0.05,'AbsTol',1e-14);

end

function test_nonfinite_fitness_cannot_trigger_termination(test_case)

minimisation_state = statistical_state([Inf;1],[0;1],[1;2]);
minimisation_state.results.feasible_best = struct( ...
    'available',true,'fitness',-Inf,'constraint_violation',0);
minimisation_state.fitness.terminate_value = 0;
minimisation_state = isymreg_check_termination(minimisation_state);
verifyFalse(test_case,minimisation_state.state.terminate);

maximisation_state = statistical_state([0;1],[0;1],[1;2]);
maximisation_state.fitness.minimisation = false;
maximisation_state.results.feasible_best = struct( ...
    'available',true,'fitness',Inf,'constraint_violation',0);
maximisation_state.fitness.terminate_value = 0;
maximisation_state = isymreg_check_termination(maximisation_state);
verifyFalse(test_case,maximisation_state.state.terminate);

end

function test_physical_components_and_bounds_are_weighted_once(test_case)

isr = physical_state;
isr = isymreg_apply_physical_constraints(isr);
diagnostics = isr.fitness.physical_diagnostics{1};
components = diagnostics.physical.component_violations;
bound_violation = diagnostics.output_bounds.violation;
expected = (2*components.dimensions+5*components.monotonicity+ ...
    11*bound_violation)/(2+5+11);
verifyEqual(test_case,isr.fitness.constraint_violation,expected, ...
    'AbsTol',1e-12);
verifyEqual(test_case,diagnostics.combination_weights.enabled, ...
    [true true false true]);
verifyEqual(test_case,diagnostics.combination_weights.active, ...
    [true true false true]);
old_weight = (2+5)/2;
old_value = (old_weight*isr.fitness.physical_violation+ ...
    11*bound_violation)/(old_weight+11);
verifyGreaterThan(test_case,abs(isr.fitness.constraint_violation-old_value),1e-6);

end

function isr = statistical_state(fitness_values,violations,complexity)

isr = isymreg_defaults;
population_size = numel(fitness_values);
isr.runcontrol.pop_size = population_size;
isr.runcontrol.timeout = Inf;
isr.state.count = 1;
isr.state.runTimeElapsed = 0;
isr.state.terminate = false;
isr.state.terminationReason = '';
isr.results.best = struct('about','Best individual on training data');
isr.results.history.bestfitness = zeros(2,1);
isr.results.history.meanfitness = zeros(2,1);
isr.results.history.std_devfitness = zeros(2,1);
isr.pop = repmat({{'x1'}},population_size,1);
isr.fitness.values = reshape(fitness_values,[],1);
isr.fitness.constraint_violation = reshape(violations,[],1);
isr.fitness.complexity = reshape(complexity,[],1);
isr.fitness.returnvalues = repmat({[0;1]},population_size,1);
isr.fitness.minimisation = true;
isr.fitness.complexityMeasure = true;
isr.fitness.terminate = true;

end

function isr = physical_state

isr = isymreg_defaults;
isr.runcontrol.usecache = false;
isr.state.count = 1;
isr.results = struct;
isr.nodes.inputs.num_inp = 1;
isr.nodes.inputs.names = {'x'};
isr.userdata.xtrain = [-1;0;1];
isr.userdata.ytrain = isr.userdata.xtrain;
isr.pop = {{'x1'}};
isr.fitness.returnvalues = {[0;-1]};
isr.fitness.constraints.output_bounds = [-0.25 0.25];
isr.fitness.physical.enable = true;
isr.fitness.physical.strict = true;
isr.fitness.physical.dimensions.enable = true;
isr.fitness.physical.dimensions.input_dimensions = 1;
isr.fitness.physical.dimensions.expected_gene_dimensions = 0;
isr.fitness.physical.monotonicity.enable = true;
isr.fitness.physical.monotonicity.constraints = struct( ...
    'input_index',1,'output_index',1,'direction','increasing', ...
    'tolerance',0,'scale',1,'weight',1);
isr.fitness.physical.conservation.enable = false;
isr.fitness.physical.output_bounds.enable = true;
isr.fitness.physical.output_bounds.scale = 1;
isr.fitness.physical.weights.dimensions = 2;
isr.fitness.physical.weights.monotonicity = 5;
isr.fitness.physical.weights.conservation = 100;
isr.fitness.physical.weights.output_bounds = 11;

end
