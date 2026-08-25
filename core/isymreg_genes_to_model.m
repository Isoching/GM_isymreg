function isr_model = isymreg_genes_to_model(isr,genes,uniqueGeneList,tbxStats,createSyms,modelStruc,fastSymMode)

if nargin < 3
    error('Usage: model = isymreg_genes_to_model(isr,genes,unique_gene_list)');
end

if nargin < 6 || isempty(fastSymMode)
    fastSymMode = false;
end

if nargin < 6 || isempty(modelStruc)
    modelStruc = true;
end

if nargin < 5 || isempty(createSyms)
    createSyms = true;
end

if nargin < 4 || isempty(tbxStats)
    tbxStats = false;
end

uniqueGeneList = unique(uniqueGeneList);
noGene = (uniqueGeneList == 0);
uniqueGeneList(noGene) = [];

geneStrs = genes.uniqueGenesCoded(uniqueGeneList)';

isr_model = isymreg_model_to_struct(isr,geneStrs,tbxStats,createSyms,modelStruc,fastSymMode);
isr_model.source = 'isymreg_genes_to_model';
