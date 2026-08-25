function [unique_count,unique_fraction,signatures] = ...
        isymreg_population_structural_diversity(isr,population)

if nargin < 2 || isempty(population)
    population = isr.pop;
end
if ~iscell(population) || isempty(population)
    error('ISYMREG:InvalidStructuralPopulation', ...
        'Structural diversity requires a nonempty cell population.');
end
population = reshape(population,[],1);
population_size = numel(population);
registry = isymreg_build_function_registry(isr);
signatures = cell(population_size,1);
for population_index = 1:population_size
    try
        signatures{population_index} = isymreg_structural_signature( ...
            isr,population{population_index},registry);
    catch
        signatures{population_index} = raw_signature( ...
            population{population_index});
    end
end
unique_count = numel(unique(signatures));
unique_fraction = unique_count/population_size;

end

function signature = raw_signature(individual)

genes = sort(reshape(individual,1,[]));
parts = cell(1,numel(genes));
for gene_index = 1:numel(genes)
    gene = genes{gene_index};
    if isstring(gene) && isscalar(gene)
        gene = char(gene);
    end
    parts{gene_index} = [sprintf('%d:',numel(gene)) gene];
end
signature = ['raw_structure_v1:' ...
    isymreg_hash_bytes(strjoin(parts,'|'))];

end
