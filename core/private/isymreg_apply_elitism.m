function [isr,new_population] = isymreg_apply_elitism( ...
    isr,new_population,offspring_count,elite_count)

[~,sort_index] = sort(isr.fitness.values);

if ~isr.fitness.minimisation
    sort_index = flipud(sort_index);
end

for elite_index = 1:elite_count
    old_index = sort_index(elite_index);

    if elite_index == 1
        best_indices = find( ...
            isr.fitness.values == isr.fitness.values(old_index));
        [~,complexity_index] = sort(isr.fitness.complexity(best_indices));
        old_index = best_indices(complexity_index(1));
    end

    new_index = offspring_count + elite_index;
    copied_individual = isr.pop{old_index,1};

    if isr.runcontrol.usecache
        cached_data.complexity = isr.fitness.complexity(old_index,1);
        cached_data.returnvalues = isr.fitness.returnvalues{old_index,1};
        cached_data.value = isr.fitness.values(old_index,1);
        isr.fitness.cache(new_index) = cached_data;
    end

    new_population{new_index,1} = copied_individual;
end
