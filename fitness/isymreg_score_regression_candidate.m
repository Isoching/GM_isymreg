function score = isymreg_score_regression_candidate(isr,individual,options)

if nargin < 3 || isempty(options)
    options = struct;
end

[training_inputs,training_response] = training_data(isr);
individual = normalize_individual(individual);
options = complete_options(options,isr,training_response);
score = empty_score(individual,size(training_response,2));

try
    [design_matrix,gene_outputs,evaluation_strings] = ...
        isymreg_evaluate_genes(isr,individual,training_inputs,struct('partition','train'));
    coefficient_options = options.coefficient_options;
    coefficient_options.output_weights = options.output_weights;
    [coefficients,active_gene_mask,fit_diagnostics] = ...
        isymreg_fit_sparse_coefficients(design_matrix,training_response,coefficient_options);
    prediction = design_matrix*coefficients;
    residual = training_response-prediction;
    rmse_per_output = sqrt(mean(residual.^2,1));
    scaled_residual = residual./options.output_scale;
    normalized_rmse_per_output = sqrt(mean(scaled_residual.^2,1));
    aggregate_rmse = sqrt(sum(options.output_weights.*(rmse_per_output.^2)));
    data_loss = sqrt(sum(options.output_weights.*(normalized_rmse_per_output.^2)));
    constraint_penalty = output_constraint_penalty(prediction,options);
    complexity = isymreg_tree_complexity(individual);

    score.valid = true;
    score.message = '';
    score.individual = individual;
    score.evaluation_strings = evaluation_strings;
    score.design_matrix = design_matrix;
    score.gene_outputs = gene_outputs;
    score.coefficients = coefficients;
    score.active_gene_mask = active_gene_mask;
    score.prediction = prediction;
    score.residual = residual;
    score.rmse_per_output = rmse_per_output;
    score.normalized_rmse_per_output = normalized_rmse_per_output;
    score.aggregate_rmse = aggregate_rmse;
    score.data_loss = data_loss;
    score.constraint_penalty = constraint_penalty;
    score.complexity = complexity;
    score.objective = data_loss+constraint_penalty+options.complexity_weight*complexity;
    score.fit_diagnostics = fit_diagnostics;
catch exception
    score.message = exception.message;
    score.error_identifier = exception.identifier;
end

end

function [inputs,response] = training_data(isr)

if ~isfield(isr,'userdata') || ~isstruct(isr.userdata) || ...
        ~isfield(isr.userdata,'xtrain') || ~isfield(isr.userdata,'ytrain')
    error('ISYMREG:MissingTrainingData','Training inputs and responses are required.');
end

inputs = isr.userdata.xtrain;
response = isr.userdata.ytrain;
validateattributes(inputs,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(response,{'numeric'},{'2d','real','finite','nonempty'});

if isvector(response) && size(response,1) ~= size(inputs,1) && ...
        numel(response) == size(inputs,1)
    response = response(:);
end
if size(inputs,1) ~= size(response,1)
    error('ISYMREG:TrainingDimensionMismatch','Training inputs and responses must have the same number of rows.');
end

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

for gene_index = 1:numel(individual)
    if isstring(individual{gene_index}) && isscalar(individual{gene_index})
        individual{gene_index} = char(individual{gene_index});
    end
    if ~ischar(individual{gene_index}) || size(individual{gene_index},1) ~= 1
        error('ISYMREG:InvalidIndividual','Every gene must be a character vector or string scalar.');
    end
end

end

function options = complete_options(options,isr,response)

output_count = size(response,2);
configured_outputs = isymreg_regression_output_options(isr,output_count);
defaults.output_weights = configured_outputs.output_weights;
defaults.output_scale = configured_outputs.output_scale;
defaults.complexity_weight = 0;
defaults.output_bounds = resolve_output_bounds(isr,output_count);
defaults.constraint_penalty_weight = resolve_penalty_weight(isr);
defaults.coefficient_options = struct;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

if ~isfield(options.coefficient_options,'lambda') || isempty(options.coefficient_options.lambda)
    options.coefficient_options.lambda = resolve_lambda(isr);
end
if ~isfield(options.coefficient_options,'contribution_threshold')
    options.coefficient_options.contribution_threshold = 0;
end

validateattributes(options.output_weights,{'numeric'},{'vector','numel',output_count,'real','finite','nonnegative'});
validateattributes(options.output_scale,{'numeric'},{'vector','numel',output_count,'real','finite','positive'});
validateattributes(options.complexity_weight,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.constraint_penalty_weight,{'numeric'},{'scalar','real','finite','nonnegative'});

options.output_weights = reshape(double(options.output_weights),1,[]);
if sum(options.output_weights) <= 0
    error('ISYMREG:InvalidOutputWeights','At least one output weight must be positive.');
end
options.output_weights = options.output_weights/sum(options.output_weights);
options.output_scale = reshape(double(options.output_scale),1,[]);
options.output_bounds = normalize_output_bounds(options.output_bounds,output_count);

end

function value = resolve_lambda(isr)

value = 0;
if isfield(isr,'fitness') && isfield(isr.fitness,'regression') && ...
        isfield(isr.fitness.regression,'lambda') && ~isempty(isr.fitness.regression.lambda)
    value = isr.fitness.regression.lambda;
end

end

function value = resolve_penalty_weight(isr)

value = 0;
if isfield(isr,'fitness') && isfield(isr.fitness,'constraints') && ...
        isfield(isr.fitness.constraints,'penalty_weight') && ...
        ~isempty(isr.fitness.constraints.penalty_weight)
    value = isr.fitness.constraints.penalty_weight;
end

end

function bounds = resolve_output_bounds(isr,output_count)

bounds = repmat([-Inf Inf],output_count,1);
if isfield(isr,'fitness') && isfield(isr.fitness,'constraints') && ...
        isfield(isr.fitness.constraints,'output_bounds') && ...
        ~isempty(isr.fitness.constraints.output_bounds)
    bounds = isr.fitness.constraints.output_bounds;
end

end

function bounds = normalize_output_bounds(bounds,output_count)

validateattributes(bounds,{'numeric'},{'2d','real','nonempty'});
if isvector(bounds) && numel(bounds) == 2
    bounds = repmat(reshape(bounds,1,2),output_count,1);
elseif ~isequal(size(bounds),[output_count 2])
    error('ISYMREG:InvalidOutputBounds','Output bounds must contain one lower and upper bound per output.');
end
if any(isnan(bounds(:))) || any(bounds(:,1) > bounds(:,2))
    error('ISYMREG:InvalidOutputBounds','Every output lower bound must not exceed its upper bound.');
end

end

function penalty = output_constraint_penalty(prediction,options)

if options.constraint_penalty_weight <= 0
    penalty = 0;
    return;
end

lower = options.output_bounds(:,1)';
upper = options.output_bounds(:,2)';
violation = max(lower-prediction,0)+max(prediction-upper,0);
scaled_violation = violation./options.output_scale;
per_output = sqrt(mean(scaled_violation.^2,1));
penalty = options.constraint_penalty_weight*sqrt( ...
    sum(options.output_weights.*(per_output.^2)));

end

function score = empty_score(individual,output_count)

score.valid = false;
score.message = '';
score.error_identifier = '';
score.individual = individual;
score.evaluation_strings = {};
score.design_matrix = [];
score.gene_outputs = [];
score.coefficients = [];
score.active_gene_mask = false(numel(individual),1);
score.prediction = [];
score.residual = [];
score.rmse_per_output = Inf(1,output_count);
score.normalized_rmse_per_output = Inf(1,output_count);
score.aggregate_rmse = Inf;
score.data_loss = Inf;
score.constraint_penalty = Inf;
score.complexity = isymreg_tree_complexity(individual);
score.objective = Inf;
score.fit_diagnostics = struct;

end
