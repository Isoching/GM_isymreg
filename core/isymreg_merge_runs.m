function isr1 = isymreg_merge_runs(isr1,isr2,multirun)

if nargin < 3
    multirun = false;
end
if ~isr1.runcontrol.quiet
    disp('Merging ISYMREG populations ...');
end

if ~isequal(isr1.nodes.inputs,isr2.nodes.inputs)
    error('ISYMREG structures cannot be merged because the input nodes are not configured identically.');
end
if ~isequal(isr1.nodes.functions,isr2.nodes.functions)
    error('ISYMREG structures cannot be merged because the function nodes are not configured identically.');
end

population_size_1 = isr1.runcontrol.pop_size;
population_size_2 = isr2.runcontrol.pop_size;
first_population = isymreg_capture_population(isr1);
second_population = isymreg_capture_population(isr2);
merged_population = isymreg_concatenate_populations( ...
    first_population,second_population);
merged_population.source = 'isymreg_merge_runs';
isr1 = isymreg_restore_population(isr1,merged_population);
isr1.fitness = remove_fields(isr1.fitness,{'r2val','r2test'});

if better_training_result(isr2.results.best,isr1.results.best,isr1.fitness)
    isr1.results.best = isr2.results.best;
end

if ~isfield(isr1.results,'hall_of_fame')
    isr1.results.hall_of_fame = isymreg_empty_hall_of_fame(isr1);
end
if ~isfield(isr2.results,'hall_of_fame')
    isr2.results.hall_of_fame = isymreg_empty_hall_of_fame(isr2);
end
isr1.results.hall_of_fame = isymreg_merge_hall_of_fame( ...
    isr1.results.hall_of_fame,isr2.results.hall_of_fame, ...
    isr1.fitness.minimisation,feasibility_tolerance(isr1));
isr1.results = remove_fields(isr1.results, ...
    {'selected','selection','test_audit','valbest','testbest'});

if ~isr1.info.merged && ~isr2.info.merged
    isr1.info.mergedPopSizes = [population_size_1 population_size_2];
elseif isr1.info.merged && ~isr2.info.merged
    isr1.info.mergedPopSizes = [isr1.info.mergedPopSizes population_size_2];
elseif ~isr1.info.merged && isr2.info.merged
    isr1.info.mergedPopSizes = [population_size_1 isr2.info.mergedPopSizes];
else
    isr1.info.mergedPopSizes = [isr1.info.mergedPopSizes isr2.info.mergedPopSizes];
end

isr1.info.merged = isr1.info.merged+1;
isr1.info.duplicatesRemoved = false;
if multirun
    isr1.info.stopTime = isr2.info.stopTime;
end

end

function value = feasibility_tolerance(isr)

value = 1e-12;
if isfield(isr,'selection') && isfield(isr.selection,'environmental') && ...
        isfield(isr.selection.environmental,'feasibility_tolerance')
    value = isr.selection.environmental.feasibility_tolerance;
end

end

function value = better_training_result(candidate,current,fitness_settings)

candidate_complexity = result_complexity(candidate,fitness_settings.complexityMeasure);
current_complexity = result_complexity(current,fitness_settings.complexityMeasure);
if fitness_settings.minimisation
    value = candidate.fitness < current.fitness || ...
        (candidate.fitness == current.fitness && candidate_complexity < current_complexity);
else
    value = candidate.fitness > current.fitness || ...
        (candidate.fitness == current.fitness && candidate_complexity < current_complexity);
end

end

function value = result_complexity(result,use_expressional_complexity)

if use_expressional_complexity
    value = result.complexity;
else
    value = result.nodecount;
end

end

function value = remove_fields(value,names)

present = names(isfield(value,names));
if ~isempty(present)
    value = rmfield(value,present);
end

end
