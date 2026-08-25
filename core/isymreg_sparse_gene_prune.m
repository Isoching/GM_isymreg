function [pruned_individual,coefficients,active_gene_mask,diagnostics] = isymreg_sparse_gene_prune(isr,individual,options)

if nargin < 3 || isempty(options)
    options = struct;
end

individual = normalize_individual(individual);
fit_options = sparse_fit_options(options);
score_options = resolve_score_options(options);
score_options.coefficient_options = fit_options;
initial_score = isymreg_score_regression_candidate(isr,individual,score_options);

if ~initial_score.valid
    error('ISYMREG:SparsePruningFailed','The candidate could not be scored before pruning: %s',initial_score.message);
end

active_gene_mask = initial_score.active_gene_mask(:);
if ~any(active_gene_mask)
    [~,best_index] = max(initial_score.fit_diagnostics.contribution);
    active_gene_mask(best_index) = true;
end

pruned_individual = individual(active_gene_mask');
refit_options = score_options;
refit_options.coefficient_options.contribution_threshold = 0;
refit_options.coefficient_options.minimum_genes = 1;
final_score = isymreg_score_regression_candidate(isr,pruned_individual,refit_options);

if ~final_score.valid
    error('ISYMREG:SparsePruningFailed','The pruned candidate could not be refitted: %s',final_score.message);
end

coefficients = final_score.coefficients;
diagnostics.original_gene_count = numel(individual);
diagnostics.active_gene_count = numel(pruned_individual);
diagnostics.removed_gene_indices = find(~active_gene_mask)';
diagnostics.active_gene_mask = active_gene_mask;
diagnostics.standardized_contribution = initial_score.fit_diagnostics.contribution;
diagnostics.initial_score = initial_score;
diagnostics.final_score = final_score;
diagnostics.refitted = true;

end

function individual = normalize_individual(individual)

if ischar(individual)
    individual = {individual};
elseif isstring(individual)
    individual = cellstr(individual(:))';
elseif iscell(individual)
    individual = reshape(individual,1,[]);
else
    error('ISYMREG:InvalidIndividual','An individual must contain one or more text gene expressions.');
end

if isempty(individual)
    error('ISYMREG:InvalidIndividual','An individual must contain at least one gene.');
end

end

function fit_options = sparse_fit_options(options)

names = {'lambda','contribution_threshold','minimum_genes','max_iterations','output_weights'};
fit_options = struct;
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(options,name) && ~isempty(options.(name))
        fit_options.(name) = options.(name);
    end
end

end

function score_options = resolve_score_options(options)

if isfield(options,'score_options') && ~isempty(options.score_options)
    score_options = options.score_options;
else
    score_options = struct;
end

if isfield(options,'output_weights') && ~isempty(options.output_weights)
    score_options.output_weights = options.output_weights;
end

end
