function genes = isymreg_unique_genes(isr,model_list)

if nargin < 1
    disp('Basic usage is isymreg_unique_genes(isr).');
    if nargout > 0
        genes = [];
    end
    return;
end

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if nargin < 2
    model_list = 1:isr.runcontrol.pop_size;
end

if ~isymreg_is_regression_fitness(isr)
    error('This function supports multigene regression populations only.');
end

if ~isnumeric(model_list) || size(model_list,1) > 1
    error('Supplied model list must be a row vector of model indices.');
end

old_matlab_version = verLessThan('matlab','7.7.0');
supplied_model_count = numel(model_list);
models = cell(supplied_model_count,1);
all_genes = {};
disp(['Scanning ' num2str(supplied_model_count) ' models ...']);

for model_index = 1:supplied_model_count
    models{model_index} = isymreg_model_to_struct( ...
        isr,model_list(model_index),false,false,false);
    if models{model_index}.valid
        all_genes = append_model_genes(all_genes,models{model_index});
    end
end

if supplied_model_count == isr.runcontrol.pop_size
    result_names = {'best','selected','valbest','testbest'};
    for result_index = 1:numel(result_names)
        result_name = result_names{result_index};
        if ~isfield(isr.results,result_name)
            continue;
        end
        result_model = isymreg_model_to_struct( ...
            isr,result_name,false,false,false);
        if result_model.valid
            all_genes = append_model_genes(all_genes,result_model);
        end
    end
end

if isempty(all_genes)
    error('No valid models found in supplied population list.');
end

unique_coded_genes = unique(all_genes);
disp(['Total encoded genes found: ' num2str(numel(all_genes))]);
disp(['Unique encoded genes found: ' num2str(numel(unique_coded_genes))]);
disp('Decoding and simplifying genes ...');

genes.uniqueGenesCoded = unique_coded_genes;
genes.uniqueGenesDecoded = isymreg_reformat_expression(isr,unique_coded_genes)';
genes.numModelsScanned = supplied_model_count;
symbolic_genes = cell(numel(genes.uniqueGenesDecoded),1);
simplified_genes = cell(numel(genes.uniqueGenesDecoded),1);
simplified_gene_text = cell(numel(genes.uniqueGenesDecoded),1);

for gene_index = 1:numel(symbolic_genes)
    disp(['Simplifying gene ' num2str(gene_index)]);
    symbolic_genes{gene_index} = sym(genes.uniqueGenesDecoded{gene_index});
    try
        simplified_genes{gene_index} = isymreg_simplify_symbolic( ...
            symbolic_genes{gene_index},10,old_matlab_version,true);
    catch
        warning(['Could not simplify gene ' num2str(gene_index)]);
        simplified_genes{gene_index} = symbolic_genes{gene_index};
    end
    simplified_gene_text{gene_index} = char(simplified_genes{gene_index});
end

[~,unique_indices] = unique(simplified_gene_text);
unique_indices = sort(unique_indices);
genes.uniqueGenesSym = simplified_genes(unique_indices);
genes.uniqueGenesCoded = genes.uniqueGenesCoded(unique_indices);
genes.uniqueGenesDecoded = genes.uniqueGenesDecoded(unique_indices);
genes.numUniqueGenes = numel(genes.uniqueGenesSym);
genes.totalGenes = numel(all_genes);
disp(['Unique decoded genes found: ' num2str(genes.numUniqueGenes)]);

isr.pop = genes.uniqueGenesCoded;
isr.state.run_completed = true;
isr.state.force_compute_theta = true;
isr.runcontrol.pop_size = genes.numUniqueGenes;
isr.userdata.showgraphs = false;
isr.userdata.stats = false;

partitions = isymreg_dataset_partitions(isr,{'train','validation'});
partition_outputs = initialize_partition_outputs(partitions,genes.numUniqueGenes);
training_correlations = zeros(genes.numUniqueGenes,1);
gene_complexity = zeros(genes.numUniqueGenes,1);

for gene_index = 1:genes.numUniqueGenes
    evaluation_string = isymreg_tree_to_eval_string( ...
        genes.uniqueGenesCoded{gene_index},isr);
    isr.state.current_individual = gene_index;
    [fitness,isr,~,training_prediction,~,~,~,~,~,~, ...
        training_design,test_design,validation_design] = ...
        feval(isr.fitness.fitfun,{evaluation_string},isr);

    if isinf(fitness)
        continue;
    end

    correlation = abs(corrcoef(training_prediction,partitions(1).response));
    training_correlations(gene_index) = correlation(1,2);
    gene_complexity(gene_index) = ...
        isymreg_tree_complexity(genes.uniqueGenesCoded{gene_index});
    returned_designs = {training_design,validation_design,test_design};

    for partition_index = 1:numel(partitions)
        if ~isempty(returned_designs{partition_index})
            partition_outputs{partition_index}(:,gene_index) = ...
                returned_designs{partition_index}(:,2);
        elseif gene_index == 1
            partition_outputs{partition_index} = [];
        end
    end
end

genes.about = 'A struct containing unique genes from a population.';
genes.geneOutputsTrain = partition_outputs{1};
genes.geneOutputsVal = partition_outputs{2};
genes.geneOutputsTest = partition_outputs{3};
genes.rtrain = training_correlations;
genes.complexity = gene_complexity;
genes.filtered = false;
genes = orderfields(genes);
genes.source = 'uniqueGenes';

function all_genes = append_model_genes(all_genes,model)

model_genes = reshape(model.genes.geneStrs,[],1);
all_genes = [all_genes;model_genes];

function outputs = initialize_partition_outputs(partitions,gene_count)

outputs = cell(1,numel(partitions));
for partition_index = 1:numel(partitions)
    if partitions(partition_index).available
        outputs{partition_index} = zeros( ...
            numel(partitions(partition_index).response),gene_count);
    else
        outputs{partition_index} = [];
    end
end
