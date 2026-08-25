function isr = isymreg_apply_island_migration(isr)

settings = isr.evolution.islands;
if ~settings.enable
    return;
end
snapshot = isymreg_capture_population(isr);
generation = isr.state.count-1;
[islands,initialized] = resolve_islands(isr,snapshot,settings,generation);
migration_diagnostics = empty_migration_diagnostics(settings,generation,islands);
if generation > 0 && ...
        mod(generation,settings.migration.interval) == 0 && ...
        settings.migration.migrant_count > 0
    migration_options = settings.migration;
    migration_options.generation = generation;
    migration_options = rmfield(migration_options,'interval');
    migration_options.feasibility_tolerance = ...
        isr.selection.environmental.feasibility_tolerance;
    migration_options.minimisation = isr.fitness.minimisation;
    [islands,migration_diagnostics] = ...
        isymreg_migrate_islands(islands,migration_options);
    migration_diagnostics.executed = true;
    migration_diagnostics.generation = generation;
end

combined = isymreg_concatenate_populations(num2cell(islands));
combined.source = 'isymreg_apply_island_migration';
isr = isymreg_restore_population(isr,combined);
isr.state.islands = islands;
isr.state.island_assignments = assignments_from_islands(islands);
isr.state.island_diagnostics = migration_diagnostics;
summary = struct('generation',generation,'initialized',initialized, ...
    'island_sizes',[islands.population_size], ...
    'migration',migration_diagnostics);
if ~isfield(isr.results,'island_evolution') || ...
        ~isstruct(isr.results.island_evolution)
    isr.results.island_evolution = struct('history',{{}},'latest',struct);
end
isr.results.island_evolution.history{end+1,1} = summary;
isr.results.island_evolution.latest = summary;

end

function [islands,initialized] = resolve_islands( ...
        isr,snapshot,settings,generation)

initialized = false;
if isfield(isr.state,'island_assignments') && ...
        valid_assignments(isr.state.island_assignments, ...
        numel(snapshot.records),settings.count)
    islands = islands_from_assignments( ...
        snapshot,isr.state.island_assignments,settings.count,generation,isr);
    return;
end
options = struct('shuffle',settings.shuffle_initial,'generation',generation, ...
    'operator_state',operator_state(isr),'annealing_state',annealing_state(isr));
[islands,~] = isymreg_initialize_islands(snapshot,settings.count,options);
initialized = true;

end

function islands = islands_from_assignments( ...
        snapshot,assignments,island_count,generation,isr)

assignments = reshape(double(assignments),[],1);
island_cells = cell(1,island_count);
all_names = {};
for island_index = 1:island_count
    indices = find(assignments == island_index);
    if isempty(indices)
        error('ISYMREG:EmptyIsland','Every configured island must contain candidates.');
    end
    island = isymreg_subset_population(snapshot,indices);
    island.source = ['isymreg_island_' num2str(island_index)];
    island.island_index = island_index;
    island.generation = generation;
    island.operator_state = operator_state(isr);
    island.annealing_state = annealing_state(isr);
    island = isymreg_normalize_population_snapshot(island,false);
    island_cells{island_index} = island;
    all_names = union(all_names,fieldnames(island),'stable');
end
for island_index = 1:island_count
    island = island_cells{island_index};
    for name_index = 1:numel(all_names)
        name = all_names{name_index};
        if ~isfield(island,name)
            island.(name) = [];
        end
    end
    island_cells{island_index} = orderfields(island,all_names);
end
islands = reshape([island_cells{:}],1,[]);

end

function value = valid_assignments(assignments,count,island_count)

value = isnumeric(assignments) && isvector(assignments) && ...
    numel(assignments) == count && isreal(assignments) && ...
    all(isfinite(assignments(:))) && all(assignments(:) >= 1) && ...
    all(assignments(:) <= island_count) && all(mod(assignments(:),1) == 0) && ...
    numel(unique(assignments(:))) == island_count;

end

function assignments = assignments_from_islands(islands)

assignments = zeros(sum([islands.population_size]),1);
first_index = 1;
for island_index = 1:numel(islands)
    last_index = first_index+islands(island_index).population_size-1;
    assignments(first_index:last_index) = island_index;
    first_index = last_index+1;
end

end

function value = operator_state(isr)

value = struct;
if isfield(isr.state,'operator_adaptation')
    value = isr.state.operator_adaptation;
end

end

function value = annealing_state(isr)

value = struct;
if isfield(isr.state,'annealing')
    value = isr.state.annealing;
end

end

function diagnostics = empty_migration_diagnostics(settings,generation,islands)

sizes = [islands.population_size];
diagnostics = struct('topology',settings.migration.topology, ...
    'attempted',0,'accepted',0,'skipped_duplicate',0, ...
    'skipped_capacity',0,'movements',repmat(struct( ...
    'source_island',0,'destination_island',0,'source_index',0, ...
    'destination_index',0,'hash',''),0,1),'initial_sizes',sizes, ...
    'final_sizes',sizes,'executed',false,'generation',generation);

end
