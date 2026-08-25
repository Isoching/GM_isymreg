function [offspring,parent_index,mutation_type] = ...
        isymreg_create_mutation_offspring(isr,requested_mutation_type)

if nargin < 2
    requested_mutation_type = [];
end

parent_index = isymreg_select_parent(isr);
parent = isr.pop{parent_index};

if isr.genes.multigene
    parent_gene_count = numel(parent);
    target_gene_index = ceil(rand * parent_gene_count);
    target_gene = parent{1,target_gene_index};
else
    target_gene_index = 1;
    target_gene = parent{1};
end

mutation_succeeded = false;

for attempt = 1:10
    [mutated_gene,mutation_type] = isymreg_mutate_tree( ...
        target_gene,isr,requested_mutation_type);
    mutated_gene_depth = isymreg_tree_depth(mutated_gene);

    if mutated_gene_depth <= isr.treedef.max_depth
        if isinf(isr.treedef.max_nodes)
            mutation_succeeded = true;
            break;
        end

        mutated_gene_nodes = isymreg_tree_node_count(mutated_gene);
        if mutated_gene_nodes <= isr.treedef.max_nodes
            mutation_succeeded = true;
            break;
        end
    end
end

if ~mutation_succeeded
    mutated_gene = target_gene;
end

parent{1,target_gene_index} = mutated_gene;
offspring = parent;
