function [offspring,parent_indices] = ...
        isymreg_create_crossover_offspring(isr,available_slots)

high_level_crossover = false;

if isr.genes.multigene
    if rand < isr.genes.operators.p_cross_hi
        high_level_crossover = true;
    end
end

dad_index = isymreg_select_parent(isr);
dad = isr.pop{dad_index};
dad_gene_count = numel(dad);
mum_index = isymreg_select_parent(isr);
mum = isr.pop{mum_index};
mum_gene_count = numel(mum);
parent_indices = [dad_index mum_index];

if high_level_crossover
    if mum_gene_count > 1 || dad_gene_count > 1
        dad_selection = rand(1,dad_gene_count) < isr.genes.operators.hi_cross_rate;
        mum_selection = rand(1,mum_gene_count) < isr.genes.operators.hi_cross_rate;

        if ~any(dad_selection)
            dad_selection(1,ceil(dad_gene_count * rand)) = true;
        end

        if ~any(mum_selection)
            mum_selection(1,ceil(mum_gene_count * rand)) = true;
        end

        dad_selected_genes = dad(dad_selection);
        mum_selected_genes = mum(mum_selection);
        dad_remaining_genes = dad(~dad_selection);
        mum_remaining_genes = mum(~mum_selection);
        mum_offspring = [mum_remaining_genes dad_selected_genes];
        dad_offspring = [dad_remaining_genes mum_selected_genes];
        max_genes = isr.genes.max_genes;
        offspring = {mum_offspring(1:min(end,max_genes))};

        if available_slots > 1
            offspring{2,1} = dad_offspring(1:min(end,max_genes));
        end

        return;
    end

    high_level_crossover = false;
end

if ~high_level_crossover
    if isr.genes.multigene
        dad_target_index = ceil(rand * dad_gene_count);
        mum_target_index = ceil(rand * mum_gene_count);
        dad_target_gene = dad{1,dad_target_index};
        mum_target_gene = mum{1,mum_target_index};
    else
        dad_target_index = 1;
        mum_target_index = 1;
        dad_target_gene = dad{1};
        mum_target_gene = mum{1};
    end

    crossover_succeeded = false;

    for attempt = 1:10
        [son,daughter] = isymreg_crossover(mum_target_gene,dad_target_gene,isr);
        son_depth = isymreg_tree_depth(son);

        if son_depth <= isr.treedef.max_depth
            daughter_depth = isymreg_tree_depth(daughter);
            if daughter_depth <= isr.treedef.max_depth
                if isinf(isr.treedef.max_nodes)
                    crossover_succeeded = true;
                    break;
                end

                son_nodes = isymreg_tree_node_count(son);
                if son_nodes <= isr.treedef.max_nodes
                    daughter_nodes = isymreg_tree_node_count(daughter);
                    if daughter_nodes <= isr.treedef.max_nodes
                        crossover_succeeded = true;
                        break;
                    end
                end
            end
        end
    end

    if ~crossover_succeeded
        son = dad_target_gene;
        daughter = mum_target_gene;
    end

    dad{1,dad_target_index} = son;
    offspring = {dad};

    if available_slots > 1
        mum{1,mum_target_index} = daughter;
        offspring{2,1} = mum;
    end
end
