function [selected,diagnostics,assignments] = ...
        isymreg_select_island_populations(parents,offspring, ...
        parent_assignments,offspring_assignments,island_count,options)

parents = isymreg_normalize_population_snapshot(parents,false);
offspring = isymreg_normalize_population_snapshot(offspring,false);
parent_assignments = validate_assignments( ...
    parent_assignments,numel(parents.records),island_count,'parent');
offspring_assignments = validate_assignments( ...
    offspring_assignments,numel(offspring.records),island_count,'offspring');

selected_islands = cell(1,island_count);
island_diagnostics = cell(1,island_count);
assignments = zeros(numel(parents.records),1);
write_index = 1;
for island_index = 1:island_count
    parent_indices = find(parent_assignments == island_index);
    offspring_indices = find(offspring_assignments == island_index);
    if isempty(parent_indices) || isempty(offspring_indices)
        error('ISYMREG:EmptyIsland', ...
            'Every island requires parent and offspring candidates.');
    end
    parent_island = isymreg_subset_population(parents,parent_indices);
    offspring_island = isymreg_subset_population(offspring,offspring_indices);
    [selected_islands{island_index},island_diagnostics{island_index}] = ...
        isymreg_environmental_select(parent_island,offspring_island, ...
        numel(parent_indices),options);
    selected_islands{island_index}.source = ...
        ['isymreg_island_' num2str(island_index)];
    last_index = write_index+numel(parent_indices)-1;
    assignments(write_index:last_index) = island_index;
    write_index = last_index+1;
end

selected = isymreg_concatenate_populations(selected_islands);
selected.source = 'isymreg_select_island_populations';
selected.island_assignments = assignments;
selected = isymreg_normalize_population_snapshot(selected,false);
diagnostics.mode = 'islands';
diagnostics.island_count = island_count;
diagnostics.candidate_count = numel(parents.records)+numel(offspring.records);
diagnostics.target_size = numel(selected.records);
diagnostics.selected_hashes = reshape({selected.records.hash},[],1);
diagnostics.component_sizes = [numel(parents.records) numel(offspring.records)];
diagnostics.islands = island_diagnostics;
diagnostics.island_assignments = assignments;

end

function assignments = validate_assignments(assignments,count,island_count,label)

if ~isnumeric(assignments) || ~isvector(assignments) || ...
        numel(assignments) ~= count || ~isreal(assignments) || ...
        any(~isfinite(assignments(:))) || any(assignments(:) < 1) || ...
        any(assignments(:) > island_count) || any(mod(assignments(:),1) ~= 0)
    error('ISYMREG:InvalidIslandAssignments', ...
        '%s island assignments must identify one valid island per candidate.',label);
end
assignments = reshape(double(assignments),[],1);

end
