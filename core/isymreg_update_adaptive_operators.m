function isr = isymreg_update_adaptive_operators( ...
        isr,offspring_snapshot,selected_snapshot)

settings = isr.evolution.operator_adaptation;
if ~settings.enable
    return;
end
offspring_snapshot = isymreg_normalize_population_snapshot( ...
    offspring_snapshot,false);
selected_snapshot = isymreg_normalize_population_snapshot( ...
    selected_snapshot,false);
offspring_count = numel(offspring_snapshot.records);
lineages = resolve_lineages(isr,offspring_snapshot,offspring_count);
survivors = false(offspring_count,1);
for record_index = 1:numel(selected_snapshot.records)
    details = selected_snapshot.records(record_index).details;
    if isfield(details,'genetic_offspring_index') && ...
            isnumeric(details.genetic_offspring_index) && ...
            isscalar(details.genetic_offspring_index) && ...
            isfinite(details.genetic_offspring_index)
        offspring_index = details.genetic_offspring_index;
        if offspring_index >= 1 && offspring_index <= offspring_count && ...
                mod(offspring_index,1) == 0
            survivors(offspring_index) = true;
        end
    end
end
survivor_rewards = double(survivors);
rewards = survivor_rewards;
reproduction_reward_weight = settings.reproduction_reward_weight;
for lineage_index = 1:numel(lineages)
    if strcmpi(lineages(lineage_index).operator,'reproduction')
        rewards(lineage_index) = ...
            reproduction_reward_weight*rewards(lineage_index);
    end
end
if isfield(isr.state,'operator_adaptation')
    state = isr.state.operator_adaptation;
else
    state = struct;
end
[state,diagnostics] = isymreg_update_operator_adaptation( ...
    state,lineages,rewards,settings);
isr.state.operator_adaptation = state;
isr.operators.mutation.p_mutate = state.operator_probabilities(1);
isr.operators.crossover.p_cross = state.operator_probabilities(2);
isr.operators.directrepro.p_direct = state.operator_probabilities(3);
isr.operators.mutation.mutate_par = state.mutation_probabilities;
isr.operators.mutation.cumsum_mutate_par = ...
    cumsum(state.mutation_probabilities);
diagnostics.generation = isr.state.count-1;
diagnostics.reward = rewards;
diagnostics.survivor_reward = survivor_rewards;
diagnostics.reproduction_reward_weight = reproduction_reward_weight;
diagnostics.survivors = find(survivors);
if ~isfield(isr.results,'operator_adaptation') || ...
        ~isstruct(isr.results.operator_adaptation)
    isr.results.operator_adaptation = struct('history',{{}},'latest',struct);
end
isr.results.operator_adaptation.history{end+1,1} = diagnostics;
isr.results.operator_adaptation.latest = diagnostics;

end

function lineages = resolve_lineages(isr,snapshot,count)

if isfield(isr.state,'offspring_genetic_lineage') && ...
        numel(isr.state.offspring_genetic_lineage) == count
    values = isr.state.offspring_genetic_lineage;
    if iscell(values)
        lineages = [values{:}];
    else
        lineages = reshape(values,1,[]);
    end
else
    lineages = [snapshot.records.lineage];
end
lineages = reshape(lineages,1,[]);

end
