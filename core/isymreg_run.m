function run_result = isymreg_run(config_function,random_seed)

if nargin < 1 || isempty(config_function)
    disp('A symbolic regression configuration function handle is required.');
    disp('Example: result = isymreg_run(@isymreg_demo_config)');
    run_result = [];
    return;
end

isr = isymreg_defaults();
if nargin < 2 || isempty(random_seed)
    isr = isymreg_seed_random(isr);
else
    isr = isymreg_seed_random(isr,random_seed);
end
isr = feval(config_function,isr);
reference_dataset_identity = [];

for run_index = 1:isr.runcontrol.runs
    isr.state.run = run_index;
    if run_index > 1 && ~isr.runcontrol.suppressConfig
        isr = feval(config_function,isr);
    end
    isr.info.configFile = config_function;
    isr = isymreg_validate_config(isr);
    current_dataset_identity = dataset_identity(isr);
    if isempty(reference_dataset_identity)
        reference_dataset_identity = current_dataset_identity;
    elseif ~isequal(reference_dataset_identity,current_dataset_identity)
        error('ISYMREG:InconsistentRunDatasets', ...
            'Every merged run must use identical training, validation, and test datasets.');
    end
    [isr,test_holdout] = seal_test_holdout(isr);
    isr = isymreg_initialize_run(isr);
    isr = evolve_run(isr,test_holdout);
    isr = isymreg_finalize_run(isr);
    isr = restore_test_holdout(isr,test_holdout);
    if run_index > 1
        run_result = isymreg_merge_runs(run_result,isr,true);
    else
        run_result = isr;
    end
end

run_result = isymreg_finalize_model_selection(run_result);
run_result = isymreg_finalize_active_learning(run_result);

end

function identity = dataset_identity(isr)

names = {'xtrain','ytrain','xval','yval','xtest','ytest'};
partitions = repmat(struct('name','','present',false,'hash',''),numel(names),1);
for field_index = 1:numel(names)
    name = names{field_index};
    partitions(field_index).name = name;
    if isfield(isr.userdata,name)
        partitions(field_index).present = true;
        partitions(field_index).hash = ...
            isymreg_hash_numeric_data(isr.userdata.(name));
    end
end
identity = struct('partitions',partitions, ...
    'raw_data',metadata_identity(isr.userdata,'raw_data'), ...
    'split',metadata_identity(isr.userdata,'split'), ...
    'scaler',metadata_identity(isr.userdata,'scaler'));

end

function identity = metadata_identity(userdata,name)

identity = struct('present',false,'numeric',false,'hash','','value',[]);
if ~isfield(userdata,name)
    return;
end
identity.present = true;
value = userdata.(name);
if isnumeric(value)
    identity.numeric = true;
    identity.hash = isymreg_hash_numeric_data(value);
else
    identity.value = value;
end

end

function [isr,holdout] = seal_test_holdout(isr)

names = {'xtest','ytest','raw_data'};
holdout = struct('names',{names},'present',false(size(names)), ...
    'values',{cell(size(names))});
if ~isymreg_is_regression_fitness(isr)
    return;
end
for field_index = 1:numel(names)
    name = names{field_index};
    if isfield(isr.userdata,name)
        holdout.present(field_index) = true;
        holdout.values{field_index} = isr.userdata.(name);
        isr.userdata = rmfield(isr.userdata,name);
    end
end

end

function isr = restore_test_holdout(isr,holdout)

for field_index = 1:numel(holdout.names)
    if holdout.present(field_index)
        name = holdout.names{field_index};
        isr.userdata.(name) = holdout.values{field_index};
    end
end

end

function isr = evolve_run(isr,test_holdout)

for generation_index = 1:isr.runcontrol.num_gen
    generation_timer = tic;
    parent_snapshot = [];
    if generation_index == 1
        isr = isymreg_build_initial_population(isr);
    else
        if isr.selection.environmental.enable
            parent_snapshot = isymreg_capture_population(isr);
        end
        isr = isymreg_build_next_population(isr);
    end

    isr = isymreg_evaluate_population(isr);
    isr = isymreg_apply_population_refinement(isr);
    isr = isymreg_apply_population_annealing(isr);
    isr = isymreg_apply_physical_constraints(isr);
    isr = isymreg_update_hall_of_fame(isr);
    isr = isymreg_apply_environmental_selection(isr,parent_snapshot);
    isr = isymreg_apply_island_migration(isr);
    isr = isymreg_update_statistics(isr);
    isr = isymreg_monitor_population_diversity(isr);
    isr = isymreg_user_callback(isr);
    isymreg_display_progress(isr);
    isr.state.runTimeElapsed = isr.state.runTimeElapsed+toc(generation_timer);
    isr = isymreg_check_termination(isr);

    if isr.runcontrol.savefreq && ~mod(isr.state.count-1,isr.runcontrol.savefreq)
        save_checkpoint(isr,test_holdout);
    end
    if isr.state.terminate
        display_termination(isr);
        break;
    end
end

end

function save_checkpoint(evolution_state,test_holdout)

isr = restore_test_holdout(evolution_state,test_holdout);
save('isymreg_checkpoint.mat','isr');

end

function display_termination(isr)

if ~isr.runcontrol.quiet
    disp(['Termination criterion met (' isr.state.terminationReason '). Terminating run.']);
end

end
