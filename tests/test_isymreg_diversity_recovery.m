function tests = test_isymreg_diversity_recovery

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

function test_recovery_requires_stagnation_and_low_diversity(test_case)

options = recovery_options;
options.stagnation_window = 2;
state = struct;
[state,first] = update_state(state,1,10,12,12,options);
[state,second] = update_state(state,2,10,3,12,options);
[state,third] = update_state(state,3,10,10,12,options);
[state,fourth] = update_state(state,4,10,3,12,options);

verifyTrue(test_case,first.improved);
verifyFalse(test_case,first.triggered);
verifyTrue(test_case,second.low_diversity);
verifyFalse(test_case,second.stagnated);
verifyFalse(test_case,second.triggered);
verifyTrue(test_case,third.stagnated);
verifyFalse(test_case,third.low_diversity);
verifyFalse(test_case,third.triggered);
verifyTrue(test_case,fourth.stagnated);
verifyTrue(test_case,fourth.low_diversity);
verifyTrue(test_case,fourth.triggered);
verifyEqual(test_case,fourth.replacement_count,3);
verifyEqual(test_case,state.pending_replacements,3);
verifyEqual(test_case,state.event_count,1);
verifyEqual(test_case,state.history.triggered,[false;false;false;true]);

end

function test_disabled_recovery_never_triggers(test_case)

options = recovery_options;
options.enable = false;
options.stagnation_window = 1;
options.minimum_unique_fraction = 1;
state = struct;
[state,~] = update_state(state,1,10,1,12,options);
[state,diagnostics] = update_state(state,2,10,1,12,options);

verifyTrue(test_case,diagnostics.stagnated);
verifyTrue(test_case,diagnostics.low_diversity);
verifyFalse(test_case,diagnostics.triggered);
verifyEqual(test_case,state.pending_replacements,0);
verifyEqual(test_case,state.event_count,0);

end

function test_improvement_and_cooldown_gate_repeated_events(test_case)

options = recovery_options;
options.stagnation_window = 1;
options.cooldown_generations = 3;
options.maximum_events = 2;
state = struct;
[state,~] = update_state(state,1,10,2,12,options);
[state,first_event] = update_state(state,2,10,2,12,options);
state.pending_replacements = 0;
[state,improvement] = update_state(state,3,9,2,12,options);
[state,cooldown] = update_state(state,4,9,2,12,options);
[state,second_event] = update_state(state,5,9,2,12,options);

verifyTrue(test_case,first_event.triggered);
verifyTrue(test_case,improvement.improved);
verifyEqual(test_case,improvement.stagnation_count,0);
verifyTrue(test_case,cooldown.stagnated);
verifyFalse(test_case,cooldown.cooled_down);
verifyFalse(test_case,cooldown.triggered);
verifyTrue(test_case,second_event.cooled_down);
verifyTrue(test_case,second_event.triggered);
verifyEqual(test_case,state.event_count,2);

end

function test_operator_adaptation_skips_recovery_lineage(test_case)

lineages = struct( ...
    'operator',{'mutation','diversity_recovery'}, ...
    'mutation_type',{1,0});
rewards = [0.25;100];
[state,diagnostics] = isymreg_update_operator_adaptation( ...
    struct,lineages,rewards,struct);
[reference,~] = isymreg_update_operator_adaptation( ...
    struct,lineages(1),rewards(1),struct);

verifyEqual(test_case,diagnostics.skipped_count,1);
verifyEqual(test_case,diagnostics.skipped_lineages,2);
verifyEqual(test_case,diagnostics.operator_attempts,[1 0 0]);
verifyEqual(test_case,diagnostics.mutation_attempts,[1 0 0 0 0 0]);
verifyEqual(test_case,state.operator_probabilities, ...
    reference.operator_probabilities,'AbsTol',1e-15);
verifyEqual(test_case,state.mutation_probabilities, ...
    reference.mutation_probabilities,'AbsTol',1e-15);
verifyEqual(test_case,state.operator_reward_sum, ...
    reference.operator_reward_sum,'AbsTol',1e-15);

end

function test_trigger_can_be_disabled_for_final_generation(test_case)

options = recovery_options;
options.stagnation_window = 1;
state = struct;
[state,~] = update_state(state,1,10,2,12,options);
statistics = struct('generation',2,'best_fitness',10, ...
    'population_size',12,'unique_count',2,'allow_trigger',false);
[state,diagnostics] = isymreg_update_diversity_recovery( ...
    state,statistics,options);

verifyTrue(test_case,diagnostics.stagnated);
verifyTrue(test_case,diagnostics.low_diversity);
verifyFalse(test_case,diagnostics.allow_trigger);
verifyFalse(test_case,diagnostics.triggered);
verifyEqual(test_case,state.pending_replacements,0);
verifyEqual(test_case,state.event_count,0);

end

function test_structural_signature_ignores_gene_order_and_constants(test_case)

isr = isymreg_electrolysis_sample_config( ...
    isymreg_defaults(),'eH2O_PTJ_HTO','smoke');
[first,first_canonical] = isymreg_structural_signature( ...
    isr,{'plus(x1,[1])','times(x2,x3)'});
[second,second_canonical] = isymreg_structural_signature( ...
    isr,{'times(x2,x3)','plus(x1,[9.5])'});
[third,~] = isymreg_structural_signature( ...
    isr,{'times(x3,x2)','plus(x1,[9.5])'});

verifyEqual(test_case,first,second);
verifyEqual(test_case,first_canonical,second_canonical);
verifyNotEqual(test_case,first,third);

end

function test_electrolysis_recovery_is_deterministic_and_test_isolated(test_case)

random_seed = 20260815;
first = isymreg_run(@(isr) sample_recovery_config(isr,0),random_seed);
second = isymreg_run(@(isr) sample_recovery_config(isr,100),random_seed);

verifyEqual(test_case,first.results.history.bestfitness, ...
    second.results.history.bestfitness,'AbsTol',0);
verifyEqual(test_case,first.results.diversity_recovery.history, ...
    second.results.diversity_recovery.history);
verifyEqual(test_case,first.results.diversity_recovery.applications, ...
    second.results.diversity_recovery.applications);
verifyEqual(test_case,first.state.diversity_recovery.history, ...
    second.state.diversity_recovery.history);
verifyEqual(test_case,first.results.selected.signature, ...
    second.results.selected.signature);
verifyEqual(test_case,{first.results.hall_of_fame.entries.signature}, ...
    {second.results.hall_of_fame.entries.signature});
verifyNotEqual(test_case,first.results.test_audit.metrics.rmse, ...
    second.results.test_audit.metrics.rmse);
verifyEqual(test_case,first.results.test_audit.evaluation_count,1);
verifyEqual(test_case,second.results.test_audit.evaluation_count,1);
verifyEqual(test_case,first.results.selection.test_evaluation_count,1);
verifyEqual(test_case,second.results.selection.test_evaluation_count,1);
verifyEqual(test_case,first.results.search_evaluations.population_slots,36);
verifyEqual(test_case,second.results.search_evaluations.population_slots,36);
verifyEqual(test_case,first.results.search_evaluations.generations,3);
verifyEqual(test_case,second.results.search_evaluations.generations,3);
verifyEqual(test_case,first.results.search_evaluations.fitness_calls+ ...
    first.results.search_evaluations.fitness_cache_hits,36);
verifyEqual(test_case,second.results.search_evaluations.fitness_calls+ ...
    second.results.search_evaluations.fitness_cache_hits,36);
verifyEqual(test_case,first.state.diversity_recovery.event_count,1);
verifyEqual(test_case,second.state.diversity_recovery.event_count,1);
verifyGreaterThan(test_case,first.state.diversity_recovery.applied_replacements,0);
verifyEqual(test_case,first.state.diversity_recovery.applied_replacements, ...
    second.state.diversity_recovery.applied_replacements);
verifyEqual(test_case,first.state.diversity_recovery.pending_replacements,0);
verifyNotEmpty(test_case,first.results.diversity_recovery.applications);
verifyEqual(test_case,sum([first.results.diversity_recovery.applications.applied]), ...
    first.state.diversity_recovery.applied_replacements);
verifyGreaterThan(test_case,sum([first.results.diversity_recovery.applications.feature_seeded_applied]),0);
verifyFalse(test_case,first.results.diversity_recovery.history(end).allow_trigger);

end


function test_recovery_training_state_ignores_validation_data(test_case)

random_seed = 20260816;
first = isymreg_run(@(isr) sample_validation_shift_config(isr,0), ...
    random_seed);
second = isymreg_run(@(isr) sample_validation_shift_config(isr,100), ...
    random_seed);

verifyEqual(test_case,first.results.history.bestfitness, ...
    second.results.history.bestfitness,'AbsTol',0);
verifyEqual(test_case,first.results.diversity_recovery.history, ...
    second.results.diversity_recovery.history);
verifyEqual(test_case,first.results.diversity_recovery.applications, ...
    second.results.diversity_recovery.applications);
verifyEqual(test_case,first.state.diversity_recovery.history, ...
    second.state.diversity_recovery.history);
verifyEqual(test_case,{first.results.hall_of_fame.entries.signature}, ...
    {second.results.hall_of_fame.entries.signature});
verifyGreaterThan(test_case, ...
    first.results.selection.validation_evaluation_count,0);
verifyGreaterThan(test_case, ...
    second.results.selection.validation_evaluation_count,0);

end

function [state,diagnostics] = update_state( ...
        state,generation,best_fitness,unique_count,population_size,options)

statistics = struct('generation',generation,'best_fitness',best_fitness, ...
    'population_size',population_size,'unique_count',unique_count);
[state,diagnostics] = isymreg_update_diversity_recovery( ...
    state,statistics,options);

end

function options = recovery_options

options = struct('enable',true,'stagnation_window',2, ...
    'improvement_tolerance',0,'minimum_unique_fraction',0.5, ...
    'replacement_fraction',0.25,'minimum_replacements',2, ...
    'cooldown_generations',3,'maximum_events',3,'minimisation',true);

end

function isr = sample_recovery_config(isr,test_response_shift)

isr = isymreg_electrolysis_sample_config(isr,'eH2O_PTJ_HTO','smoke');
isr.userdata.ytest = isr.userdata.ytest+test_response_shift;
isr.runcontrol.pop_size = 12;
isr.runcontrol.num_gen = 3;
isr.selection.tournament.size = 4;
isr.evolution.diversity_recovery.enable = true;
isr.evolution.diversity_recovery.stagnation_window = 1;
isr.evolution.diversity_recovery.improvement_tolerance = 1e12;
isr.evolution.diversity_recovery.minimum_unique_fraction = 1;
isr.evolution.diversity_recovery.replacement_fraction = 0.25;
isr.evolution.diversity_recovery.minimum_replacements = 2;
isr.evolution.diversity_recovery.cooldown_generations = 10;
isr.evolution.diversity_recovery.maximum_events = 1;
isr.evolution.diversity_recovery.duplicate_attempts = 10;

end

function isr = sample_validation_shift_config(isr,validation_response_shift)

isr = sample_recovery_config(isr,0);
isr.userdata.yval = isr.userdata.yval+validation_response_shift;

end
