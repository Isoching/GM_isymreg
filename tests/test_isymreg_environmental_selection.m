function tests = test_isymreg_environmental_selection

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

function test_capture_subset_concatenate_restore_keeps_records_aligned(test_case)

parents = synthetic_population('p',3,0);
offspring = synthetic_population('o',2,100);
parent_snapshot = isymreg_capture_population(parents);
offspring_snapshot = isymreg_capture_population(offspring);
combined = isymreg_concatenate_populations(parent_snapshot,offspring_snapshot);
subset = isymreg_subset_population(combined,[4 2 5]);
restored = isymreg_restore_population(struct,subset);

verifyEqual(test_case,subset.population_size,3);
verifyEqual(test_case,subset.hashes,{'o101';'p2';'o102'});
verifyEqual(test_case,restored.fitness.values,[101;2;102]);
verifyEqual(test_case,restored.fitness.complexity,[4;5;5]);
verifyEqual(test_case,restored.fitness.nodecount,[201;102;202]);
verifyEqual(test_case,restored.fitness.returnvalues, ...
    {[101 101.25];[2 2.25];[102 102.25]});
verifyEqual(test_case,restored.fitness.r2train,[111 12 112]);
verifyEqual(test_case,restored.fitness.fold_errors, ...
    [101 1101;2 1002;102 1102]);
verifyEqual(test_case,restored.state.population_hashes,subset.hashes);
verifyEqual(test_case,restored.state.population_lineage{1}.token,'o101');
verifyEqual(test_case,restored.state.population_lineage{2}.token,'p2');
verifyEqual(test_case,restored.pop,subset.pop);

end

function test_snapshot_records_include_shared_stage_contract(test_case)

snapshot = isymreg_capture_population(synthetic_population('p',2,0));
required = {'individual','hash','fitness','objectives','complexity', ...
    'node_count','constraint_violation','pareto_rank','crowding_distance', ...
    'coefficients','details','lineage','original_index'};
verifyTrue(test_case,all(isfield(snapshot.records,required)));
verifyEqual(test_case,snapshot.pareto_rank,[1;2]);
verifyEqual(test_case,snapshot.crowding_distance,[Inf;2]);
verifyEqual(test_case,snapshot.records(2).details.fitness_fields.r2train,12);

end

function test_merge_runs_preserves_population_aligned_metadata(test_case)

first = merge_ready_population('p',3,0,1);
second = merge_ready_population('o',2,100,2);
merged = isymreg_merge_runs(first,second,true);

verifyEqual(test_case,merged.runcontrol.pop_size,5);
verifyEqual(test_case,merged.fitness.values,[1;2;3;101;102]);
verifyEqual(test_case,merged.fitness.objectives, ...
    [[1;2;3;101;102] [4;5;6;4;5]]);
verifyEqual(test_case,merged.fitness.constraint_violation,zeros(5,1));
verifyEqual(test_case,merged.fitness.pareto_rank,[1;2;3;1;2]);
verifyEqual(test_case,merged.fitness.crowding_distance,[Inf;2;3;Inf;2]);
verifyEqual(test_case,merged.fitness.hashes,{'p1';'p2';'p3';'o101';'o102'});
verifyEqual(test_case,merged.fitness.r2train,[11 12 13 111 112]);
verifyEqual(test_case,merged.fitness.fold_errors, ...
    [1 1001;2 1002;3 1003;101 1101;102 1102]);
verifyEqual(test_case,merged.fitness.custom_signal,[1001;1002;1003;1101;1102]);
verifyEqual(test_case,numel(merged.fitness.physical_diagnostics),5);
verifyEqual(test_case,merged.fitness.physical_diagnostics{4}.token,'o101');
verifyEqual(test_case,numel(merged.state.population_details),5);
verifyEqual(test_case,merged.state.population_hashes,merged.fitness.hashes);
verifyEqual(test_case,merged.state.population_lineage{5}.token,'o102');

end

function test_objective_matrix_normalizes_maximisation(test_case)

records = [candidate_record('a',[3 4],0,4,1) ...
    candidate_record('b',[5 2],0,2,2)];
snapshot = population_snapshot(records);
snapshot.objectives_normalized = false;
snapshot.objective_directions = [-1 1];
[objectives,names,directions] = isymreg_objective_matrix(snapshot);
verifyEqual(test_case,objectives,[-3 4;-5 2]);
verifyEqual(test_case,names,{'loss','complexity'});
verifyEqual(test_case,directions,[-1 1]);

end

function test_constrained_pareto_sort_prioritizes_feasibility(test_case)

objectives = [1 4;2 3;0 0;3 2];
violation = [0;0;0.5;0];
[rank,crowding,fronts,feasible] = ...
    isymreg_constrained_pareto_sort(objectives,violation);
verifyEqual(test_case,rank,[1;1;2;1]);
verifyEqual(test_case,feasible,[true;true;false;true]);
verifyEqual(test_case,sort(fronts{1}),[1 2 4]);
verifyEqual(test_case,fronts{2},3);
verifyTrue(test_case,isinf(crowding(1)));
verifyTrue(test_case,isinf(crowding(4)));

infeasible_objectives = [1 1;2 2;0 0];
infeasible_violation = [0.2;0.1;0.2];
infeasible_rank = isymreg_constrained_pareto_sort( ...
    infeasible_objectives,infeasible_violation);
verifyEqual(test_case,infeasible_rank,[2;1;2]);

end

function test_environmental_selection_is_true_union_nsga_two(test_case)

parents = population_snapshot([ ...
    candidate_record('a',[1 5],0,5,1) ...
    candidate_record('b',[2 3],0,3,2) ...
    candidate_record('c',[4 1],0,1,3)]);
offspring = population_snapshot([ ...
    candidate_record('d',[0.5 4],0,4,4) ...
    candidate_record('e',[3 2],0,2,5) ...
    candidate_record('f',[0 0],0.1,0,6)]);
[selected,diagnostics] = isymreg_environmental_select( ...
    parents,offspring,3,struct);
[selected_again,diagnostics_again] = isymreg_environmental_select( ...
    parents,offspring,3,struct);

verifyEqual(test_case,selected.hashes,{'d';'c';'b'});
verifyEqual(test_case,diagnostics.selected_indices,[4;3;2]);
verifyEqual(test_case,diagnostics.selected_indices,diagnostics_again.selected_indices);
verifyEqual(test_case,selected.hashes,selected_again.hashes);
verifyTrue(test_case,all([selected.records.constraint_violation] == 0));
verifyFalse(test_case,ismember('f',{selected.records.hash}));
verifyTrue(test_case,diagnostics.partial_front);
verifyEqual(test_case,diagnostics.selection_front,1);
verifyEqual(test_case,diagnostics.component_sizes,[3 3]);
for record_index = 1:numel(selected.records)
    record = selected.records(record_index);
    verifyEqual(test_case,record.details.tag,record.hash);
    verifyEqual(test_case,record.lineage.token,record.hash);
    verifyEqual(test_case,record.coefficients,record.original_index+0.25);
end

end

function test_complexity_limit_uses_constraint_channel(test_case)

parents = population_snapshot([ ...
    candidate_record('a',[1 1],0,1,1) ...
    candidate_record('b',[2 2],0,2,2)]);
offspring = population_snapshot([ ...
    candidate_record('c',[0 10],0,10,3) ...
    candidate_record('d',[3 3],0,3,4)]);
options = struct('complexity_soft_limit',3,'complexity_violation_scale',2);
[selected,diagnostics] = isymreg_environmental_select( ...
    parents,offspring,2,options);
verifyFalse(test_case,ismember('c',{selected.records.hash}));
verifyGreaterThan(test_case,diagnostics.constraint_violation(3),0);
verifyEqual(test_case,diagnostics.complexity_excess,[0;0;7;0]);

end

function test_complexity_control_smooths_and_tightens_on_stagnation(test_case)

options = struct('initial_limit',10,'minimum_limit',1,'smoothing',0.5, ...
    'target_quantile',1,'stagnation_window',2,'tighten_fraction',0.2, ...
    'improvement_tolerance',0);
first = struct('complexity',[2;4;6],'best_fitness',1, ...
    'best_complexity',4,'generation',1);
[control,first_diagnostics] = isymreg_update_complexity_control( ...
    struct,first,options);
verifyEqual(test_case,control.soft_limit,8,'AbsTol',1e-12);
verifyEqual(test_case,first_diagnostics.raw_target,6,'AbsTol',1e-12);
verifyTrue(test_case,first_diagnostics.improved);

second = struct('complexity',[2;4;6],'best_fitness',1, ...
    'best_complexity',4,'generation',2);
[control,second_diagnostics] = isymreg_update_complexity_control( ...
    control,second,options);
second_limit = control.soft_limit;
verifyEqual(test_case,control.stagnation_count,1);
verifyFalse(test_case,second_diagnostics.tightened);

third = second;
third.generation = 3;
[control,third_diagnostics] = isymreg_update_complexity_control( ...
    control,third,options);
verifyTrue(test_case,third_diagnostics.tightened);
verifyEqual(test_case,control.tightening_count,1);
verifyLessThan(test_case,control.soft_limit,second_limit);
verifyGreaterThanOrEqual(test_case,control.soft_limit,control.best_complexity);

improved = struct('complexity',[4;8;12],'best_fitness',0.8, ...
    'best_complexity',5,'generation',4);
[control,improved_diagnostics] = isymreg_update_complexity_control( ...
    control,improved,options);
verifyTrue(test_case,improved_diagnostics.improved);
verifyEqual(test_case,control.stagnation_count,0);
verifyEqual(test_case,control.best_fitness,0.8);
verifyEqual(test_case,numel(control.history.soft_limit),4);

end

function test_run_uses_union_selection_and_adaptive_complexity(test_case)

result = isymreg_run(@environmental_run_config,83);
population_size = result.runcontrol.pop_size;
verifyEqual(test_case,population_size,10);
verifyEqual(test_case,result.results.hall_of_fame.total_seen,30);
verifyEqual(test_case,numel(result.results.environmental_selection.history),3);
verifyEqual(test_case,numel(result.results.complexity_control.history.soft_limit),3);
verifySize(test_case,result.fitness.objectives,[population_size 2]);
verifySize(test_case,result.fitness.pareto_rank,[population_size 1]);
verifySize(test_case,result.fitness.crowding_distance,[population_size 1]);
verifyTrue(test_case,all(isfinite(result.fitness.pareto_rank)));
verifyEqual(test_case, ...
    result.results.environmental_selection.history{2}.candidate_count,20);
verifyEqual(test_case, ...
    result.results.environmental_selection.history{3}.candidate_count,20);
verifyTrue(test_case,result.selection.environmental.enable);
verifyTrue(test_case,result.evolution.complexity_control.enable);

end

function isr = environmental_run_config(isr)

x = linspace(-1,1,20)';
isr.userdata.xtrain = x;
isr.userdata.ytrain = 1+2*x+0.4*x.^2;
isr.userdata.xval = [];
isr.userdata.yval = [];
isr.userdata.xtest = [];
isr.userdata.ytest = [];
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.nodes.inputs.names = {'x'};
isr.nodes.output.name = 'y';
isr.nodes.functions.name = {'plus','minus','times','square'};
isr.nodes.const.p_ERC = 0.25;
isr.nodes.const.range = [-2 2];
isr.nodes.const.p_int = 0;
isr.genes.max_genes = 2;
isr.treedef.max_depth = 2;
isr.treedef.max_mutate_depth = 2;
isr.runcontrol.pop_size = 10;
isr.runcontrol.num_gen = 3;
isr.runcontrol.runs = 1;
isr.runcontrol.timeout = Inf;
isr.runcontrol.verbose = 0;
isr.runcontrol.quiet = true;
isr.runcontrol.parallel.enable = false;
isr.runcontrol.parallel.auto = false;
isr.selection.environmental.enable = true;
isr.selection.elite_fraction = 0.9;
isr.evolution.complexity_control.enable = true;
isr.evolution.complexity_control.initial_limit = 20;
isr.evolution.complexity_control.stagnation_window = 2;
isr.evolution.refinement.enable = false;
isr.fitness.terminate = false;

end

function isr = synthetic_population(prefix,count,offset)

values = offset+(1:count)';
isr.pop = cell(count,1);
isr.fitness.values = values;
isr.fitness.returnvalues = cell(count,1);
isr.fitness.complexity = (1:count)'+3;
isr.fitness.nodecount = values+100;
isr.fitness.objectives = [values isr.fitness.complexity];
isr.fitness.objective_names = {'loss','complexity'};
isr.fitness.objective_directions = [1 1];
isr.fitness.objectives_normalized = true;
isr.fitness.constraint_violation = zeros(count,1);
isr.fitness.pareto_rank = (1:count)';
isr.fitness.crowding_distance = [Inf;(2:count)'];
isr.fitness.hashes = cell(count,1);
isr.fitness.r2train = reshape(values+10,1,[]);
isr.fitness.fold_errors = [values values+1000];
isr.state.population_lineage = cell(count,1);
isr.state.count = 5;
isr.state.run = 2;
for index = 1:count
    hash = [prefix num2str(values(index))];
    isr.pop{index} = {['x' num2str(values(index))]};
    isr.fitness.returnvalues{index} = [values(index) values(index)+0.25];
    isr.fitness.hashes{index} = hash;
    lineage = empty_lineage;
    lineage.token = hash;
    isr.state.population_lineage{index} = lineage;
end

end

function isr = merge_ready_population(prefix,count,offset,run_index)

population = synthetic_population(prefix,count,offset);
isr = isymreg_defaults;
isr.runcontrol.quiet = true;
isr.runcontrol.pop_size = count;
isr.pop = population.pop;
population_fitness_names = fieldnames(population.fitness);
for field_index = 1:numel(population_fitness_names)
    name = population_fitness_names{field_index};
    isr.fitness.(name) = population.fitness.(name);
end
isr.fitness.custom_signal = offset+(1001:1000+count)';
isr.fitness.physical_diagnostics = cell(count,1);
for population_index = 1:count
    isr.fitness.physical_diagnostics{population_index} = struct( ...
        'token',[prefix num2str(offset+population_index)]);
end
isr.state = population.state;
isr.state.run = run_index;
isr.info.stopTime = ['run_' num2str(run_index)];
isr.results.best = struct('fitness',isr.fitness.values(1), ...
    'complexity',isr.fitness.complexity(1), ...
    'nodecount',isr.fitness.nodecount(1), ...
    'individual',{isr.pop{1}}, ...
    'returnvalues',isr.fitness.returnvalues{1});

end

function snapshot = population_snapshot(records)

snapshot = struct('records',reshape(records,[],1), ...
    'objective_names',{{'loss','complexity'}}, ...
    'objective_directions',[1 1],'objectives_normalized',true, ...
    'source','test_population');

end

function record = candidate_record(hash,objectives,violation,complexity,index)

lineage = empty_lineage;
lineage.token = hash;
record = struct('individual',{{['gene_' hash]}},'hash',hash, ...
    'fitness',objectives(1),'objectives',objectives, ...
    'complexity',complexity,'node_count',complexity+1, ...
    'constraint_violation',violation,'pareto_rank',Inf, ...
    'crowding_distance',0,'coefficients',index+0.25, ...
    'details',struct('tag',hash),'lineage',lineage,'original_index',index);

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end
