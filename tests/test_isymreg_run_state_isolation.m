function tests = test_isymreg_run_state_isolation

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

function test_new_run_clears_fitness_state_and_restores_operators(test_case)

isr = initialization_configuration;
isr.runcontrol.usecache = false;
isr.fitness.custom_configuration = struct('scale',17);
baseline_probabilities = [0.25 0.65 0.10];
baseline_mutations = [0.50 0.20 0.10 0.10 0.05 0.05];
isr.operators.mutation.p_mutate = baseline_probabilities(1);
isr.operators.crossover.p_cross = baseline_probabilities(2);
isr.operators.directrepro.p_direct = baseline_probabilities(3);
isr.operators.mutation.mutate_par = baseline_mutations;
isr.state.run = 1;
isr = isymreg_initialize_run(isr);

population_size = isr.runcontrol.pop_size;
isr.fitness.values = (1:population_size)';
isr.fitness.returnvalues = repmat({[0;1]},population_size,1);
isr.fitness.complexity = (11:10+population_size)';
isr.fitness.objectives = [(1:population_size)' (4:3+population_size)'];
isr.fitness.objective_names = {'loss','complexity'};
isr.fitness.objective_directions = [1 1];
isr.fitness.objectives_normalized = true;
isr.fitness.constraint_violation = ones(population_size,1);
isr.fitness.violation = ones(population_size,1);
isr.fitness.violations = ones(population_size,1);
isr.fitness.hashes = repmat({'old_hash'},population_size,1);
isr.fitness.model_hashes = isr.fitness.hashes;
isr.fitness.population_hashes = isr.fitness.hashes;
isr.fitness.lineage = repmat({struct('operator','mutation')},population_size,1);
isr.fitness.pareto_rank = ones(population_size,1);
isr.fitness.crowding_distance = zeros(population_size,1);
isr.fitness.nodecount = ones(population_size,1);
isr.fitness.node_count = ones(population_size,1);
isr.fitness.physical_violation = ones(population_size,1);
isr.fitness.output_bound_violation = ones(population_size,1);
isr.fitness.physical_diagnostics = repmat({struct('old',true)},population_size,1);
isr.fitness.r2train = ones(population_size,1);
isr.fitness.candidate_scores = (21:20+population_size)';
details = repmat({struct('fitness_fields', ...
    struct('custom_signal',0))},population_size,1);
isr.state.population_details = details;
isr.fitness.custom_signal = (31:30+population_size)';
isr.state.population_hashes = isr.fitness.hashes;
isr.state.population_lineage = isr.fitness.lineage;
isr.state.refinement = struct('accepted_count',1);
isr.state.meanfitness = 2;
isr.state.terminationReason = 'old run';
isr.results.cache = struct('old',true);
isr.results.search_evaluations = struct('population_slots',91, ...
    'fitness_calls',80,'fitness_cache_hits',11,'generations',7);
isr.operators.mutation.p_mutate = 0.70;
isr.operators.crossover.p_cross = 0.20;
isr.operators.directrepro.p_direct = 0.10;
isr.operators.mutation.mutate_par = [0.05 0.05 0.10 0.20 0.30 0.30];
isr.state.run = 2;
isr = isymreg_initialize_run(isr);

verifyEqual(test_case,[isr.operators.mutation.p_mutate ...
    isr.operators.crossover.p_cross isr.operators.directrepro.p_direct], ...
    baseline_probabilities,'AbsTol',1e-15);
verifyEqual(test_case,isr.operators.mutation.mutate_par, ...
    baseline_mutations,'AbsTol',1e-15);
verifyEqual(test_case,isr.operators.mutation.cumsum_mutate_par, ...
    cumsum(baseline_mutations),'AbsTol',1e-15);
verifyEqual(test_case,isr.fitness.custom_configuration.scale,17);
verifyEqual(test_case,isr.fitness.values,zeros(population_size,1));
verifyEqual(test_case,isr.fitness.complexity,zeros(population_size,1));
verifyEqual(test_case,isr.fitness.returnvalues,cell(population_size,1));
absent_fitness = {'objectives','objective_names','objective_directions', ...
    'objectives_normalized','constraint_violation','violation','violations', ...
    'hashes','model_hashes','population_hashes','lineage','pareto_rank', ...
    'crowding_distance','nodecount','node_count','physical_violation', ...
    'output_bound_violation','physical_diagnostics','r2train', ...
    'candidate_scores','custom_signal'};
verifyFalse(test_case,any(isfield(isr.fitness,absent_fitness)));
absent_state = {'population_details','population_hashes', ...
    'population_lineage','refinement','meanfitness','terminationReason'};
verifyFalse(test_case,any(isfield(isr.state,absent_state)));
verifyFalse(test_case,isfield(isr.results,'cache'));
verifyEqual(test_case,isr.results.search_evaluations, ...
    struct('population_slots',0,'fitness_calls',0, ...
    'fitness_cache_hits',0,'generations',0));

end

function test_refinement_invalidates_candidate_metadata(test_case)

x = linspace(-1,1,51)';
y = 2+3*x;
isr = refinement_configuration(x,y);
isr.runcontrol.pop_size = 2;
isr.state.count = 1;
isr.results = struct;
isr.pop = {{'x1','square(x1)'};{'square(x1)'}};
first_score = isymreg_score_regression_candidate(isr,isr.pop{1});
second_score = isymreg_score_regression_candidate(isr,isr.pop{2});
isr.fitness.values = [first_score.objective;second_score.objective];
isr.fitness.complexity = [first_score.complexity;second_score.complexity];
isr.fitness.returnvalues = {first_score.coefficients;second_score.coefficients};
isr.state.run_baseline.fitness_configuration_fields = fieldnames(isr.fitness);
isr.fitness.objectives = [isr.fitness.values isr.fitness.complexity];
isr.fitness.objective_names = {'loss','complexity'};
isr.fitness.objective_directions = [1 1];
isr.fitness.objectives_normalized = true;
isr.fitness.constraint_violation = [1;2];
isr.fitness.hashes = {'stale_a';'stale_b'};
isr.fitness.lineage = repmat({struct('operator','mutation')},2,1);
isr.fitness.pareto_rank = [1;2];
isr.fitness.crowding_distance = [Inf;0];
isr.fitness.nodecount = [5;3];
isr.fitness.physical_violation = [1;2];
isr.fitness.physical_diagnostics = {struct('old',true);struct('old',true)};
isr.fitness.candidate_scores = [7;8];
isr.state.population_hashes = isr.fitness.hashes;
isr.state.population_lineage = isr.fitness.lineage;
isr.state.population_details = repmat({struct('old',true)},2,1);
isr.state.offspring_genetic_lineage = isr.fitness.lineage;
isr.fitness.cache = containers.Map('keytype','uint32','valuetype','any');
isr.fitness.cache(uint32(1)) = struct('old',true);
isr.evolution.refinement.enable = true;
isr.evolution.refinement.fraction = 0.5;
isr.evolution.refinement.minimum_candidates = 1;
isr.evolution.refinement.maximum_candidates = 1;
isr.evolution.refinement.constants.enable = false;
isr.evolution.refinement.pruning.enable = true;
isr.evolution.refinement.pruning.contribution_threshold = 0.05;
isr = isymreg_apply_population_refinement(isr);

verifyEqual(test_case,isr.state.refinement.accepted_count,1);
verifyEqual(test_case,isr.pop{1},{'x1'});
verifyFalse(test_case,isr.fitness.cache.isKey(uint32(1)));
absent_fitness = {'objectives','objective_names','objective_directions', ...
    'objectives_normalized','constraint_violation','hashes','lineage', ...
    'pareto_rank','crowding_distance','nodecount','physical_violation', ...
    'physical_diagnostics','candidate_scores'};
verifyFalse(test_case,any(isfield(isr.fitness,absent_fitness)));
verifyFalse(test_case,isfield(isr.state,'population_hashes'));
verifyFalse(test_case,isfield(isr.state,'population_lineage'));
verifyFalse(test_case,isfield(isr.state,'population_details'));
verifyTrue(test_case,isfield(isr.state,'offspring_genetic_lineage'));
verifySize(test_case,isr.fitness.returnvalues{1},[2 1]);

end

function test_partition_hash_tracks_mutated_training_inputs(test_case)

isr = initialization_configuration;
isr.runcontrol.usecache = true;
isr.state.run = 1;
isr = isymreg_initialize_run(isr);
original_inputs = isr.userdata.xtrain;
[~,original_output,~,original_metadata] = isymreg_evaluate_genes( ...
    isr,{'plus(x1,[1])'},original_inputs, ...
    struct('partition','train','reset_cache',true));
updated_inputs = original_inputs+10;
isr.userdata.xtrain = updated_inputs;
[~,updated_output,~,updated_metadata] = isymreg_evaluate_genes( ...
    isr,{'plus(x1,[1])'},updated_inputs,struct('partition','train'));

verifyEqual(test_case,original_output,original_inputs+1,'AbsTol',1e-15);
verifyEqual(test_case,updated_output,updated_inputs+1,'AbsTol',1e-15);
verifyNotEqual(test_case,updated_metadata.cache.dataset_hash, ...
    original_metadata.cache.dataset_hash);
verifyEqual(test_case,updated_metadata.cache.hit_mask,false);
verifyEqual(test_case,updated_metadata.cache.misses,1);

end

function isr = initialization_configuration

isr = isymreg_defaults;
isr.runcontrol.pop_size = 3;
isr.runcontrol.num_gen = 2;
isr.runcontrol.quiet = true;
isr.runcontrol.parallel.auto = false;
isr.runcontrol.parallel.enable = false;
isr.userdata.xtrain = (-1:1)';
isr.userdata.ytrain = 1+2*isr.userdata.xtrain;
isr.nodes.inputs.num_inp = 1;
isr.nodes.inputs.names = {'x1'};
isr.nodes.functions.name = {'times','plus','square'};
isr.nodes.functions.arity = [2 2 1];
isr.nodes.functions.active = true(1,3);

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
