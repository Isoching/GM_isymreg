function [coefficients,active_gene_mask,diagnostics] = isymreg_fit_sparse_coefficients(design_matrix,response,options)

if nargin < 3 || isempty(options)
    options = struct;
end

validateattributes(design_matrix,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(response,{'numeric'},{'2d','real','finite','nonempty','nrows',size(design_matrix,1)});

if size(design_matrix,2) < 2
    error('ISYMREG:MissingGeneColumns','The design matrix must contain a bias column and at least one gene column.');
end

options = complete_options(options,size(design_matrix,2)-1,size(response,2));
gene_count = size(design_matrix,2)-1;
active_gene_mask = true(gene_count,1);
coefficient_history = cell(options.max_iterations,1);
contribution_history = cell(options.max_iterations,1);
converged = false;
iteration_count = 0;

for iteration_index = 1:options.max_iterations
    iteration_count = iteration_index;
    active_design = design_matrix(:,[true;active_gene_mask]);
    active_coefficients = fit_ridge(active_design,response,options.lambda);
    coefficients = zeros(size(design_matrix,2),size(response,2));
    coefficients([true;active_gene_mask],:) = active_coefficients;
    contribution = standardized_contribution( ...
        design_matrix(:,2:end),coefficients(2:end,:),response,options.output_weights);
    coefficient_history{iteration_index} = coefficients;
    contribution_history{iteration_index} = contribution;
    next_mask = choose_active_genes(contribution,active_gene_mask, ...
        options.contribution_threshold,options.minimum_genes);

    if isequal(next_mask,active_gene_mask)
        converged = true;
        break;
    end

    active_gene_mask = next_mask;
end

active_design = design_matrix(:,[true;active_gene_mask]);
active_coefficients = fit_ridge(active_design,response,options.lambda);
coefficients = zeros(size(design_matrix,2),size(response,2));
coefficients([true;active_gene_mask],:) = active_coefficients;
contribution = standardized_contribution( ...
    design_matrix(:,2:end),coefficients(2:end,:),response,options.output_weights);
prediction = design_matrix*coefficients;
residual = response-prediction;

diagnostics.iterations = iteration_count;
diagnostics.converged = converged;
diagnostics.active_gene_count = sum(active_gene_mask);
diagnostics.active_gene_mask = active_gene_mask;
diagnostics.contribution = contribution;
diagnostics.coefficient_history = coefficient_history(1:iteration_count);
diagnostics.contribution_history = contribution_history(1:iteration_count);
diagnostics.prediction = prediction;
diagnostics.rmse_per_output = sqrt(mean(residual.^2,1));
diagnostics.output_weights = options.output_weights;
diagnostics.options = options;

end

function options = complete_options(options,gene_count,output_count)

defaults.lambda = 0;
defaults.contribution_threshold = 0;
defaults.minimum_genes = 1;
defaults.max_iterations = 8;
defaults.output_weights = ones(1,output_count)/output_count;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.lambda,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.contribution_threshold,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.minimum_genes,{'numeric'},{'scalar','integer','positive','<=',gene_count});
validateattributes(options.max_iterations,{'numeric'},{'scalar','integer','positive'});
validateattributes(options.output_weights,{'numeric'},{'vector','numel',output_count,'real','finite','nonnegative'});

options.output_weights = reshape(double(options.output_weights),1,[]);
weight_sum = sum(options.output_weights);
if weight_sum <= 0
    error('ISYMREG:InvalidOutputWeights','At least one output weight must be positive.');
end
options.output_weights = options.output_weights/weight_sum;

end

function coefficients = fit_ridge(design_matrix,response,lambda)

coefficients = isymreg_fit_linear_coefficients(design_matrix,response,lambda);

end

function contribution = standardized_contribution(gene_outputs,coefficients,response,output_weights)

centered_genes = gene_outputs-mean(gene_outputs,1);
gene_scale = sqrt(mean(centered_genes.^2,1))';
centered_response = response-mean(response,1);
response_scale = sqrt(mean(centered_response.^2,1));
fallback_scale = max(abs(response),[],1);
response_scale(response_scale <= eps) = fallback_scale(response_scale <= eps);
response_scale(response_scale <= eps) = 1;
scaled_contribution = abs(coefficients).*gene_scale;
scaled_contribution = scaled_contribution./response_scale;
contribution = sqrt(sum((scaled_contribution.^2).*output_weights,2));
contribution(~isfinite(contribution)) = 0;

end

function active_mask = choose_active_genes(contribution,current_mask,threshold,minimum_genes)

active_indices = find(current_mask);
active_contribution = contribution(active_indices);
reference = max(active_contribution);

if reference <= eps
    keep_count = min(minimum_genes,numel(active_indices));
    retained_indices = active_indices(1:keep_count);
else
    retained_indices = active_indices(active_contribution >= threshold*reference);
end

if numel(retained_indices) < minimum_genes
    [~,order] = sort(contribution,'descend');
    retained_indices = order(1:minimum_genes);
end

active_mask = false(size(current_mask));
active_mask(retained_indices) = true;

end
