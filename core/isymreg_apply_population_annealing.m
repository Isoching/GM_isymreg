function isr = isymreg_apply_population_annealing(isr)

settings = isr.evolution.annealing;
generation = isr.state.count-1;
summary = empty_summary(generation);
if ~settings.enable || generation == 0 || ...
        mod(generation,settings.interval) ~= 0
    isr = store_summary(isr,summary);
    return;
end

valid_indices = find(isfinite(isr.fitness.values(:)));
if isempty(valid_indices)
    summary.skipped_reason = 'No finite candidates were available.';
    isr = store_summary(isr,summary);
    return;
end
candidate_count = max(settings.minimum_candidates, ...
    ceil(settings.fraction*numel(valid_indices)));
candidate_count = min([candidate_count settings.maximum_candidates ...
    numel(valid_indices)]);
candidate_indices = select_candidates(isr,valid_indices,candidate_count);
snapshot = isymreg_capture_population(isr);
if isfield(isr.state,'annealing')
    annealing_state = isr.state.annealing;
else
    annealing_state = struct;
end
summary.candidate_indices = reshape(candidate_indices,1,[]);
summary.records = repmat(empty_record,1,numel(candidate_indices));

for candidate_position = 1:numel(candidate_indices)
    population_index = candidate_indices(candidate_position);
    record = snapshot.records(population_index);
    record.details.genetic_lineage = record.lineage;
    options = annealing_options(settings,generation, ...
        candidate_island(isr,population_index));
    try
        [annealed,annealing_state,diagnostics] = ...
            isymreg_anneal_individual(isr,record,options,annealing_state);
        accepted = diagnostics.accepted_count > 0;
        if accepted
            [isr,annealed] = reevaluate_candidate( ...
                isr,annealed,population_index);
            snapshot.records(population_index) = annealed;
            summary.accepted_count = summary.accepted_count+1;
        else
            summary.rejected_count = summary.rejected_count+1;
        end
        summary.records(candidate_position) = result_record( ...
            population_index,accepted,diagnostics.initial_energy, ...
            diagnostics.final_energy,diagnostics.accepted_count,'');
    catch exception
        isr.pop{population_index} = record.individual;
        isr.fitness.values(population_index) = record.fitness;
        isr.fitness.complexity(population_index) = record.complexity;
        isr.fitness.returnvalues{population_index} = record.coefficients;
        summary.failed_count = summary.failed_count+1;
        summary.records(candidate_position) = result_record( ...
            population_index,false,Inf,Inf,0,exception.message);
    end
end

isr.state.annealing = annealing_state;
if summary.accepted_count > 0
    snapshot.source = 'isymreg_apply_population_annealing';
    snapshot = isymreg_normalize_population_snapshot(snapshot,false);
    isr = isymreg_restore_population(isr,snapshot);
end
isr = store_summary(isr,summary);

end

function indices = select_candidates(isr,valid_indices,count)

fitness = isr.fitness.values(valid_indices);
if ~isr.fitness.minimisation
    fitness = -fitness;
end
complexity = isr.fitness.complexity(valid_indices);
[~,order] = sortrows([fitness complexity valid_indices],[1 2 3]);
indices = valid_indices(order(1:count));

end

function island = candidate_island(isr,index)

island = 0;
names = {'offspring_island_assignments','island_assignments'};
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(isr.state,name) && numel(isr.state.(name)) >= index
        island = isr.state.(name)(index);
        return;
    end
end

end

function options = annealing_options(settings,generation,island)

options = settings;
options.generation = generation;
options.island = island;
removable = {'enable','interval','fraction','minimum_candidates', ...
    'maximum_candidates'};
present = removable(isfield(options,removable));
if ~isempty(present)
    options = rmfield(options,present);
end

end

function [isr,record] = reevaluate_candidate(isr,record,population_index)

isr.pop{population_index} = record.individual;
isr.state.current_individual = population_index;
evaluation_strings = isymreg_tree_to_eval_string(record.individual,isr);
[fitness,isr] = feval(isr.fitness.fitfun,evaluation_strings,isr);
if isr.fitness.complexityMeasure
    complexity = isymreg_tree_complexity(record.individual);
else
    complexity = isymreg_tree_node_count(record.individual);
end
coefficients = isr.fitness.returnvalues{population_index};
if ~isfinite(fitness) || isempty(coefficients) || ...
        any(~isfinite(coefficients(:)))
    error('ISYMREG:AnnealingReevaluationFailed', ...
        'The annealed candidate failed full population fitness reevaluation.');
end
record.fitness = fitness;
record.complexity = complexity;
record.node_count = isymreg_tree_node_count(record.individual);
record.coefficients = coefficients;
record.hash = isymreg_model_signature( ...
    record.individual,coefficients,isr);
if isr.fitness.minimisation
    normalized_fitness = fitness;
else
    normalized_fitness = -fitness;
end
record.objectives = [normalized_fitness complexity];
record.details.requires_population_evaluation = false;
record.pareto_rank = Inf;
record.crowding_distance = 0;

end

function summary = empty_summary(generation)

summary = struct('generation',generation,'candidate_indices',[], ...
    'accepted_count',0,'rejected_count',0,'failed_count',0, ...
    'skipped_reason','','records',repmat(empty_record,1,0));

end

function record = empty_record

record = struct('population_index',0,'accepted',false, ...
    'initial_energy',Inf,'final_energy',Inf,'accepted_moves',0,'message','');

end

function record = result_record(index,accepted,initial_energy, ...
        final_energy,accepted_moves,message)

record = struct('population_index',index,'accepted',accepted, ...
    'initial_energy',initial_energy,'final_energy',final_energy, ...
    'accepted_moves',accepted_moves,'message',message);

end

function isr = store_summary(isr,summary)

if ~isfield(isr.results,'annealing') || ...
        ~isstruct(isr.results.annealing)
    isr.results.annealing = struct('history',summary,'latest',summary);
else
    isr.results.annealing.history(end+1,1) = summary;
    isr.results.annealing.latest = summary;
end
isr.state.annealing_diagnostics = summary;

end
