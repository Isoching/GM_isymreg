function [offspring,cached_data,parent_index] = ...
        isymreg_create_reproduction_offspring(isr)

parent_index = isymreg_select_parent(isr);
offspring = isr.pop{parent_index};
cached_data.complexity = isr.fitness.complexity(parent_index,1);
cached_data.returnvalues = isr.fitness.returnvalues{parent_index,1};
cached_data.value = isr.fitness.values(parent_index,1);
