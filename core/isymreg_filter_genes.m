function genes = isymreg_filter_genes(genes,corrThresh)

if nargin < 1
   error('Basic usage is GENEFILTER(GENES)');
end

[symbolic_available,~,~] = isymreg_toolbox_check;
if ~symbolic_available()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if nargin < 2 || isempty(corrThresh)
    corrThresh = 0.001;
end

disp(['Filtering genes with correlation threshold ' num2str(corrThresh)]);

c = abs(corrcoef(genes.geneOutputsTrain));

removals = false(genes.numUniqueGenes,1);

for i=1:genes.numUniqueGenes

    if removals(i)
        continue;
    end

    matches = find( c(:,i) >= (1 - corrThresh) );

    ident = (matches == i);
    matches(ident) = [];

    if isempty(matches)
        continue;
    end

    identComplexity = genes.complexity(i);
    for j=1:numel(matches)

        complexity = genes.complexity(matches(j));

        if identComplexity <= complexity
            removals(matches(j)) = true;
        else
            removals(i) = true;
        end

    end

end

genes.filtered = corrThresh;
genes.numUniqueGenes = genes.numUniqueGenes-sum(removals);
remain = ~removals;
genes.rtrain = genes.rtrain(remain);
genes.complexity = genes.complexity(remain);
genes.uniqueGenesSym = genes.uniqueGenesSym(remain);
genes.uniqueGenesCoded = genes.uniqueGenesCoded(remain);
genes.uniqueGenesDecoded = genes.uniqueGenesDecoded(remain);
genes.geneOutputsTrain = genes.geneOutputsTrain(:,remain);

if ~isempty(genes.geneOutputsTest)
    genes.geneOutputsTest = genes.geneOutputsTest(:,remain);
end

if ~isempty(genes.geneOutputsVal)
    genes.geneOutputsVal = genes.geneOutputsVal(:,remain);
end

disp(['Number of genes removed : ' int2str(sum(removals))]);
disp(['Number of genes retained: ' int2str(sum(remain))]);

genes.source = 'isymreg_filter_genes';
