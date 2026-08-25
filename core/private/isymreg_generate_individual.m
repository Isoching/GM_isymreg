function individual = isymreg_generate_individual(isr)

maximum_nodes = isr.treedef.max_nodes;
maximum_genes = isr.genes.max_genes;
if ~isr.genes.multigene
    maximum_genes = 1;
end
gene_count = 1;
if maximum_genes > 1
    gene_count = ceil(rand*maximum_genes);
end
individual = cell(1,gene_count);
for gene_index = 1:gene_count
    loop_count = 0;
    while true
        loop_count = loop_count+1;
        candidate = isymreg_generate_tree(isr);
        node_count = isymreg_tree_node_count(candidate);
        duplicate = false;
        if node_count <= maximum_nodes && gene_index > 1
            duplicate = any(strcmp(candidate,individual(1:gene_index-1)));
        end
        if node_count <= maximum_nodes && ~duplicate
            break;
        end
        if ~isr.runcontrol.quiet && loop_count > 10
            disp('initbuild: iterating tree build loop because of uniqueness constraints.');
        end
    end
    individual{gene_index} = candidate;
end

end
