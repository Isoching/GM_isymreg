function tests = test_isymreg_evolution_strategies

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

function test_island_initialization_balances_total_population(test_case)

records = repmat(candidate_record('h1',1,1,1,{'x1'},1),10,1);
for record_index = 1:numel(records)
    records(record_index).hash = ['h' num2str(record_index)];
    records(record_index).original_index = record_index;
end
snapshot = struct('records',records,'label','population_snapshot');
[islands,diagnostics] = isymreg_initialize_islands( ...
    snapshot,3,struct('shuffle',false,'generation',4));
verifyEqual(test_case,[islands.population_size],[4 3 3]);
verifyEqual(test_case,sum([islands.population_size]),10);
verifyEqual(test_case,diagnostics.total_population_size,10);
verifyTrue(test_case,diagnostics.balanced);
verifyEqual(test_case,islands(1).label,'population_snapshot');
all_hashes = arrayfun(@(island) {island.records.hash},islands,'UniformOutput',false);
verifyEqual(test_case,numel(unique([all_hashes{:}])),10);
for island_index = 1:numel(islands)
    lineage = [islands(island_index).records.lineage];
    verifyEqual(test_case,{lineage.operator}, ...
        repmat({'initialization'},1,numel(lineage)));
    verifyEqual(test_case,[lineage.generation],4*ones(1,numel(lineage)));
    verifyEqual(test_case,[lineage.island],island_index*ones(1,numel(lineage)));
end

end

function test_ring_migration_uses_rank_crowding_and_avoids_duplicates(test_case)

first_records = [ ...
    candidate_record('a',1,Inf,1,{'x1'},1) ...
    candidate_record('b',1,5,2,{'x1'},2) ...
    candidate_record('c',3,0,8,{'x1'},3)];
second_records = [ ...
    candidate_record('a',1,4,2,{'x1'},4) ...
    candidate_record('d',1,Inf,1,{'x1'},5) ...
    candidate_record('e',5,0,9,{'x1'},6)];
[first_records.refinement_tag] = deal('source');
first_records(2).lineage = struct('operator','mutation');
islands(1) = island_snapshot(first_records,1);
islands(2) = island_snapshot(second_records,2);
[migrated,diagnostics] = isymreg_migrate_islands( ...
    islands,struct('migrant_count',2,'generation',7));
verifyEqual(test_case,arrayfun(@(island) numel(island.records),migrated),[3 3]);
verifyEqual(test_case,diagnostics.accepted,2);
verifyEqual(test_case,diagnostics.skipped_duplicate,2);
first_hashes = {migrated(1).records.hash};
second_hashes = {migrated(2).records.hash};
verifyTrue(test_case,ismember('d',first_hashes));
verifyFalse(test_case,ismember('c',first_hashes));
verifyTrue(test_case,ismember('b',second_hashes));
verifyFalse(test_case,ismember('e',second_hashes));
verifyEqual(test_case,numel(unique(first_hashes)),3);
verifyEqual(test_case,numel(unique(second_hashes)),3);
verifyTrue(test_case,isfield(migrated(1).records,'refinement_tag'));
verifyTrue(test_case,isfield(migrated(2).records,'refinement_tag'));
movement = diagnostics.movements(strcmp({diagnostics.movements.hash},'b'));
verifyEqual(test_case,movement.source_island,1);
verifyEqual(test_case,movement.destination_island,2);
migrant_record = migrated(2).records(movement.destination_index);
verifyEqual(test_case,migrant_record.details.migration_history.generation,7);
verifyEqual(test_case,migrant_record.details.migration_history.source_island,1);
verifyEqual(test_case,migrant_record.details.migration_history.destination_island,2);
migrant_lineage = migrant_record.lineage;
verifyTrue(test_case,all(isfield(migrant_lineage, ...
    {'operator','mutation_type','parent_hashes','generation','island'})));
lineages = [[migrated(1).records.lineage] [migrated(2).records.lineage]];
verifyEqual(test_case,numel(lineages),6);

end

function test_migration_reranks_each_island_with_current_constraints(test_case)

first_records = [ ...
    constrained_record('a',9,0,4,[4 2],0) ...
    constrained_record('b',9,0,1,[1 5],0.2) ...
    constrained_record('c',9,0,3,[3 3],0)];
second_records = [ ...
    constrained_record('d',8,0,2,[2 4],0) ...
    constrained_record('e',8,0,5,[5 1],0.2) ...
    constrained_record('f',8,0,6,[6 6],0)];
islands(1) = island_snapshot(first_records,1);
islands(2) = island_snapshot(second_records,2);
[migrated,~] = isymreg_migrate_islands(islands,struct( ...
    'migrant_count',1,'generation',7,'feasibility_tolerance',0.25));
known_hashes = {'a','b','c','d','e','f'};
known_violation = [0 0.2 0 0 0.2 0];
for island_index = 1:numel(migrated)
    records = migrated(island_index).records;
    for record_index = 1:numel(records)
        source_index = find(strcmp(known_hashes,records(record_index).hash),1);
        verifyEqual(test_case,records(record_index).constraint_violation, ...
            known_violation(source_index));
    end
    objectives = vertcat(records.objectives);
    violation = reshape([records.constraint_violation],[],1);
    [expected_rank,expected_crowding] = isymreg_constrained_pareto_sort( ...
        objectives,violation,struct('feasibility_tolerance',0.25));
    verifyEqual(test_case,reshape([records.pareto_rank],[],1),expected_rank);
    verifyEqual(test_case,reshape([records.crowding_distance],[],1), ...
        expected_crowding);
    verifyFalse(test_case,all([records.pareto_rank] == 8) || ...
        all([records.pareto_rank] == 9));
end

end

function test_migration_tie_break_respects_maximisation(test_case)

first_records = [ ...
    candidate_record('source_high',1,2,9,{'x1'},1) ...
    candidate_record('source_low',1,2,1,{'x1'},2)];
second_records = [ ...
    candidate_record('destination_low',1,2,2,{'x1'},3) ...
    candidate_record('destination_high',1,2,8,{'x1'},4)];
islands(1) = maximisation_island(first_records,1);
islands(2) = maximisation_island(second_records,2);
[migrated,diagnostics] = isymreg_migrate_islands( ...
    islands,struct('migrant_count',1,'generation',7));
verifyEqual(test_case,diagnostics.accepted,2);
verifyEqual(test_case,sort({migrated(1).records.hash}), ...
    sort({'source_high','destination_high'}));
verifyEqual(test_case,sort({migrated(2).records.hash}), ...
    sort({'source_high','destination_high'}));
verifyFalse(test_case,any(ismember({'source_low','destination_low'}, ...
    [{migrated(1).records.hash} {migrated(2).records.hash}])));
override_islands(1) = maximisation_island(first_records,1);
override_islands(2) = maximisation_island(second_records,2);
override_islands(1).fitness_minimisation = true;
override_islands(2).fitness_minimisation = true;
[override_migrated,~] = isymreg_migrate_islands(override_islands,struct( ...
    'migrant_count',1,'generation',7,'minimisation',false));
verifyEqual(test_case,sort({override_migrated(1).records.hash}), ...
    sort({'source_high','destination_high'}));
verifyEqual(test_case,sort({override_migrated(2).records.hash}), ...
    sort({'source_high','destination_high'}));

end

function test_annealing_accepts_training_improvement(test_case)

x = linspace(-1.25,1.25,81)';
isr = annealing_configuration(x,sin(2.2*x));
isr.userdata.xval = NaN;
isr.userdata.yval = NaN;
isr.userdata.xtest = NaN;
isr.userdata.ytest = NaN;
record = candidate_record('initial_hash',1,Inf,Inf, ...
    {'sin(times([1.4],x1))'},1);
options = struct('steps',1,'initial_temperature',0, ...
    'proposal_function',@improving_proposal,'generation',5,'island',2);
[record,state,diagnostics] = isymreg_anneal_individual(isr,record,options);
verifyEqual(test_case,record.individual,{'sin(times([2.2],x1))'});
verifyEqual(test_case,diagnostics.accepted_count,1);
verifyEqual(test_case,diagnostics.improved_count,1);
verifyLessThan(test_case,diagnostics.final_energy,diagnostics.initial_energy);
verifyEqual(test_case,state.accepted,1);
verifyEqual(test_case,record.lineage.operator,'annealing');
verifyEqual(test_case,record.lineage.parent_hashes,{'initial_hash'});
verifyEqual(test_case,record.lineage.generation,5);
verifyEqual(test_case,record.lineage.island,2);
verifyEqual(test_case,record.hash,isymreg_model_signature( ...
    record.individual,record.coefficients,isr));

end

function test_zero_temperature_rejects_worse_annealing_move(test_case)

x = linspace(-1.25,1.25,81)';
isr = annealing_configuration(x,sin(2.2*x));
initial = {'sin(times([2.2],x1))'};
record = candidate_record('best_hash',1,Inf,0,initial,1);
options = struct('steps',1,'initial_temperature',0, ...
    'proposal_function',@worse_proposal);
[record,state,diagnostics] = isymreg_anneal_individual(isr,record,options);
verifyEqual(test_case,record.individual,initial);
verifyEqual(test_case,diagnostics.accepted_count,0);
verifyGreaterThan(test_case,diagnostics.delta_trace,0);
verifyEqual(test_case,diagnostics.acceptance_probability,0);
verifyEqual(test_case,state.accepted,0);

end

function test_annealing_accepts_custom_objective_builder(test_case)

x = linspace(-1.25,1.25,81)';
response = [sin(2.2*x) 2*sin(2.2*x)];
isr = annealing_configuration(x,response);
isr.fitness.constraints.output_bounds = [-Inf Inf;0 0];
record = candidate_record('initial_hash',1,Inf,Inf, ...
    {'sin(times([1.4],x1))'},1);
record.objectives = [Inf Inf Inf];
options = struct('steps',1,'initial_temperature',0, ...
    'proposal_function',@improving_proposal, ...
    'objective_function',@three_objectives, ...
    'score_options',struct('output_weights',[1 0]));
[record,~,diagnostics] = isymreg_anneal_individual(isr,record,options);
verifyEqual(test_case,diagnostics.accepted_count,1);
verifySize(test_case,record.objectives,[1 3]);
verifyEqual(test_case,record.objectives(2),record.complexity);
verifyGreaterThan(test_case,record.constraint_violation,0);
verifyEqual(test_case,record.objectives(3),record.constraint_violation);

end

function test_annealing_rejects_objective_schema_mismatch(test_case)

x = linspace(-1.25,1.25,81)';
isr = annealing_configuration(x,sin(2.2*x));
record = candidate_record('initial_hash',1,Inf,Inf, ...
    {'sin(times([1.4],x1))'},1);
record.objectives = [Inf Inf Inf];
options = struct('steps',1,'initial_temperature',0, ...
    'proposal_function',@improving_proposal);
verifyError(test_case,@() isymreg_anneal_individual(isr,record,options), ...
    'ISYMREG:AnnealingObjectiveCountMismatch');

end

function test_operator_choice_builds_complete_lineage(test_case)

state.operator_probabilities = [1 0 0];
state.mutation_probabilities = [0 0 1 0 0 0];
state.minimum_operator_probability = 0;
state.minimum_mutation_probability = 0;
[choice,lineage,state] = isymreg_choose_operator(state,{'p1','p2'},9,3);
verifyEqual(test_case,choice.operator,'mutation');
verifyEqual(test_case,choice.mutation_type,3);
verifyEqual(test_case,choice.mutation_name,'gaussian_constant');
verifyEqual(test_case,lineage.operator,'mutation');
verifyEqual(test_case,lineage.mutation_type,3);
verifyEqual(test_case,lineage.parent_hashes,{'p1','p2'});
verifyEqual(test_case,lineage.generation,9);
verifyEqual(test_case,lineage.island,3);
verifyEqual(test_case,sum(state.operator_probabilities),1,'AbsTol',1e-15);
verifyEqual(test_case,sum(state.mutation_probabilities),1,'AbsTol',1e-15);

end

function test_operator_choice_enforces_exploration_floors(test_case)

state.operator_probabilities = [1 0 0];
state.mutation_probabilities = [1 0 0 0 0 0];
[~,~,state] = isymreg_choose_operator(state,{},0,1);
verifyGreaterThanOrEqual(test_case,state.operator_probabilities,0.02);
verifyGreaterThanOrEqual(test_case,state.mutation_probabilities,0.01);
verifyEqual(test_case,sum(state.operator_probabilities),1,'AbsTol',1e-14);
verifyEqual(test_case,sum(state.mutation_probabilities),1,'AbsTol',1e-14);

end

function test_operator_rewards_update_both_probability_levels(test_case)

state.operator_probabilities = ones(1,3)/3;
state.mutation_probabilities = ones(1,6)/6;
lineages = [ ...
    lineage_record('mutation',3) ...
    lineage_record('mutation',3) ...
    lineage_record('mutation',1) ...
    lineage_record('crossover',0) ...
    lineage_record('reproduction',0) ...
    lineage_record('annealing',0)];
rewards = [2;2;0;0;-1;100];
options = struct('learning_rate',1,'reward_decay',0, ...
    'minimum_operator_probability',0.05,'minimum_mutation_probability',0.02);
[state,diagnostics] = isymreg_update_operator_adaptation( ...
    state,lineages,rewards,options);
verifyGreaterThan(test_case,state.operator_probabilities(1),state.operator_probabilities(2));
verifyGreaterThan(test_case,state.operator_probabilities(2),state.operator_probabilities(3));
verifyGreaterThan(test_case,state.mutation_probabilities(3),state.mutation_probabilities(1));
verifyGreaterThanOrEqual(test_case,state.operator_probabilities,0.05);
verifyGreaterThanOrEqual(test_case,state.mutation_probabilities,0.02);
verifyEqual(test_case,sum(state.operator_probabilities),1,'AbsTol',1e-14);
verifyEqual(test_case,sum(state.mutation_probabilities),1,'AbsTol',1e-14);
verifyEqual(test_case,diagnostics.operator_attempts,[3 1 1]);
verifyEqual(test_case,diagnostics.mutation_attempts,[1 0 2 0 0 0]);
verifyEqual(test_case,state.operator_successes,[2 0 0]);
verifyEqual(test_case,state.mutation_successes,[0 0 2 0 0 0]);
verifyEqual(test_case,diagnostics.skipped_lineages,6);
verifyEqual(test_case,diagnostics.skipped_count,1);
[state,~] = isymreg_update_operator_adaptation( ...
    state,lineage_record('crossover',0),0);
verifyEqual(test_case,state.minimum_operator_probability,0.05);
verifyEqual(test_case,state.minimum_mutation_probability,0.02);
verifyGreaterThanOrEqual(test_case,state.operator_probabilities,0.05);
verifyGreaterThanOrEqual(test_case,state.mutation_probabilities,0.02);

end

function test_unobserved_operator_credit_decays(test_case)

state.operator_probabilities = ones(1,3)/3;
state.mutation_probabilities = ones(1,6)/6;
state.operator_credit = [2 0 0];
state.mutation_credit = [1 0 0 0 0 0];
options = struct('reward_decay',0.5,'learning_rate',0.2);
[state,~] = isymreg_update_operator_adaptation( ...
    state,lineage_record('crossover',0),0,options);
verifyEqual(test_case,state.operator_credit,[1 0 0],'AbsTol',1e-15);
verifyEqual(test_case,state.mutation_credit,[0.5 0 0 0 0 0],'AbsTol',1e-15);

end

function test_nonadaptive_batches_leave_credit_unchanged(test_case)

state.operator_credit = [2 1 0];
state.mutation_credit = [1 0 0 0 0 0];
[empty_state,empty_diagnostics] = isymreg_update_operator_adaptation( ...
    state,struct('operator',{},'mutation_type',{}),[]);
[skipped_state,skipped_diagnostics] = isymreg_update_operator_adaptation( ...
    state,lineage_record('annealing',0),1);
verifyEqual(test_case,empty_state.operator_credit,state.operator_credit);
verifyEqual(test_case,skipped_state.operator_credit,state.operator_credit);
verifyEqual(test_case,empty_state.mutation_credit,state.mutation_credit);
verifyEqual(test_case,skipped_state.mutation_credit,state.mutation_credit);
verifyEqual(test_case,empty_diagnostics.skipped_count,0);
verifyEqual(test_case,skipped_diagnostics.skipped_count,1);

end

function test_nonmutation_lineage_rejects_mutation_type(test_case)

lineage = lineage_record('crossover',2);
verifyError(test_case,@() isymreg_update_operator_adaptation( ...
    struct,lineage,1),'ISYMREG:InvalidLineage');

end

function test_run_integrates_islands_annealing_and_operator_adaptation(test_case)

result = isymreg_run(@evolution_strategy_config,97);
verifyEqual(test_case,result.runcontrol.pop_size,12);
verifyEqual(test_case,result.results.hall_of_fame.total_seen,48);
verifyEqual(test_case,numel(result.results.island_evolution.history),4);
verifyEqual(test_case,numel(result.results.operator_adaptation.history),3);
verifyEqual(test_case,numel(result.results.annealing.history),4);
verifyEqual(test_case,result.state.operator_adaptation.update_count,3);
verifyEqual(test_case,sort(unique(result.state.island_assignments)),[1;2;3]);
verifyEqual(test_case,accumarray(result.state.island_assignments,1),[4;4;4]);
verifyEqual(test_case,result.results.environmental_selection.history{2}.mode, ...
    'islands');
for generation_index = 2:4
    island_summary = result.results.island_evolution.history{generation_index};
    verifyTrue(test_case,island_summary.migration.executed);
    annealing_summary = result.results.annealing.history(generation_index);
    verifyNotEmpty(test_case,annealing_summary.candidate_indices);
end
operator_state = result.state.operator_adaptation;
verifyEqual(test_case,sum(operator_state.operator_probabilities),1, ...
    'AbsTol',1e-14);
verifyEqual(test_case,sum(operator_state.mutation_probabilities),1, ...
    'AbsTol',1e-14);
verifyGreaterThanOrEqual(test_case,operator_state.operator_probabilities,0.02);
verifyGreaterThanOrEqual(test_case,operator_state.mutation_probabilities,0.01);
lineages = [result.state.offspring_genetic_lineage{:}];
verifyTrue(test_case,all(ismember([lineages.island],[1 2 3])));
verifyTrue(test_case,all(ismember({lineages.operator}, ...
    {'mutation','crossover','reproduction'})));

end

function isr = evolution_strategy_config(isr)

x = linspace(-1,1,24)';
isr.userdata.xtrain = x;
isr.userdata.ytrain = 0.5+1.7*x-0.3*x.^2;
isr.userdata.xval = [];
isr.userdata.yval = [];
isr.userdata.xtest = [];
isr.userdata.ytest = [];
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.nodes.inputs.names = {'x'};
isr.nodes.output.name = 'y';
isr.nodes.functions.name = {'plus','minus','times','square'};
isr.nodes.const.p_ERC = 0.3;
isr.nodes.const.range = [-2 2];
isr.nodes.const.p_int = 0;
isr.genes.max_genes = 2;
isr.treedef.max_depth = 2;
isr.treedef.max_mutate_depth = 2;
isr.runcontrol.pop_size = 12;
isr.runcontrol.num_gen = 4;
isr.runcontrol.runs = 1;
isr.runcontrol.timeout = Inf;
isr.runcontrol.verbose = 0;
isr.runcontrol.quiet = true;
isr.runcontrol.parallel.enable = false;
isr.runcontrol.parallel.auto = false;
isr.selection.environmental.enable = true;
isr.evolution.complexity_control.enable = true;
isr.evolution.islands.enable = true;
isr.evolution.islands.count = 3;
isr.evolution.islands.shuffle_initial = false;
isr.evolution.islands.migration.interval = 1;
isr.evolution.islands.migration.migrant_count = 1;
isr.evolution.annealing.enable = true;
isr.evolution.annealing.interval = 1;
isr.evolution.annealing.fraction = 0.1;
isr.evolution.annealing.maximum_candidates = 2;
isr.evolution.annealing.steps = 2;
isr.evolution.operator_adaptation.enable = true;
isr.evolution.refinement.enable = false;
isr.fitness.terminate = false;

end

function record = candidate_record(hash,rank,crowding,fitness,individual,index)

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);
record = struct('individual',{individual},'hash',hash,'fitness',fitness, ...
    'objectives',[fitness 1],'complexity',1,'constraint_violation',0, ...
    'pareto_rank',rank,'crowding_distance',crowding,'coefficients',[], ...
    'details',struct,'lineage',lineage,'node_count',1,'original_index',index);

end

function record = constrained_record(hash,rank,crowding,fitness,objectives,violation)

record = candidate_record(hash,rank,crowding,fitness,{'x1'},1);
record.objectives = objectives;
record.constraint_violation = violation;

end

function island = island_snapshot(records,index)

island = struct('records',reshape(records,[],1),'island_index',index, ...
    'population_size',numel(records),'generation',6, ...
    'operator_state',struct,'annealing_state',struct);

end

function island = maximisation_island(records,index)

island = island_snapshot(records,index);
island.fitness_minimisation = false;
island.objective_names = {'fitness','complexity'};
island.objective_directions = [-1 1];
island.objectives_normalized = false;

end

function lineage = lineage_record(operator,mutation_type)

lineage = struct('operator',operator,'mutation_type',mutation_type, ...
    'parent_hashes',{{'parent'}},'generation',1,'island',1);

end

function isr = annealing_configuration(inputs,response)

isr = isymreg_defaults;
isr.userdata.xtrain = inputs;
isr.userdata.ytrain = response;
isr.fitness.regression.lambda = 1e-12;
isr.fitness.constraints.output_bounds = [-Inf Inf];
isr.fitness.constraints.penalty_weight = 0;
isr.nodes.functions.name = {'times','sin'};
isr.nodes.functions.arity = [2 1];
isr.nodes.functions.active = true(1,2);

end

function proposal = improving_proposal(~,~,~)

proposal = {'sin(times([2.2],x1))'};

end

function proposal = worse_proposal(~,~,~)

proposal = {'sin(times([1.4],x1))'};

end

function objectives = three_objectives(score,record)

objectives = [score.data_loss score.complexity record.constraint_violation];

end
