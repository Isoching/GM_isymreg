function [records,summary] = isymreg_refine_population(isr,records,options)

if nargin < 3 || isempty(options)
    options = struct;
end

if ~isstruct(records) || isempty(records) || ~isfield(records,'individual')
    error('ISYMREG:InvalidCandidateRecords','Candidate records must be a nonempty structure array with an individual field.');
end

options = complete_options(options);
summary.candidate_count = numel(records);
summary.refined_count = 0;
summary.constant_optimization_count = 0;
summary.pruned_count = 0;
summary.failed_count = 0;
summary.total_removed_genes = 0;

for candidate_index = 1:numel(records)
    initial_individual = records(candidate_index).individual;
    initial_score = isymreg_score_regression_candidate( ...
        isr,initial_individual,options.score_options);
    current_individual = initial_individual;
    constant_diagnostics = struct;
    pruning_diagnostics = struct;
    failure_message = '';

    try
        if options.constants.enable
            constant_options = options.constants;
            constant_options = rmfield(constant_options,'enable');
            constant_options.score_options = options.score_options;
            [current_individual,~,constant_diagnostics] = ...
                isymreg_optimize_tree_constants(isr,current_individual,constant_options);
            if constant_diagnostics.accepted
                summary.constant_optimization_count = ...
                    summary.constant_optimization_count+1;
            end
        end

        if options.pruning.enable
            pruning_options = options.pruning;
            pruning_options = rmfield(pruning_options,'enable');
            pruning_options.score_options = options.score_options;
            original_gene_count = numel(current_individual);
            [current_individual,~,~,pruning_diagnostics] = ...
                isymreg_sparse_gene_prune(isr,current_individual,pruning_options);
            removed_count = original_gene_count-numel(current_individual);
            if removed_count > 0
                summary.pruned_count = summary.pruned_count+1;
                summary.total_removed_genes = summary.total_removed_genes+removed_count;
            end
        end

        final_score = isymreg_score_regression_candidate( ...
            isr,current_individual,options.score_options);
        if ~final_score.valid
            error('ISYMREG:CandidateRefinementFailed','%s',final_score.message);
        end
    catch exception
        failure_message = exception.message;
        summary.failed_count = summary.failed_count+1;
        if ~options.continue_on_error
            rethrow(exception);
        end
        current_individual = initial_individual;
        final_score = initial_score;
    end

    changed = ~isequal(current_individual,initial_individual);
    if changed
        summary.refined_count = summary.refined_count+1;
    end

    records(candidate_index).individual = current_individual;
    records(candidate_index).fitness = final_score.objective;
    records(candidate_index).coefficients = final_score.coefficients;
    records(candidate_index).complexity = final_score.complexity;
    records(candidate_index).evaluation = final_score;
    records(candidate_index).refinement = build_refinement_record( ...
        initial_score,final_score,changed,failure_message, ...
        constant_diagnostics,pruning_diagnostics);
end

end

function options = complete_options(options)

defaults.constants = struct('enable',true);
defaults.pruning = struct('enable',true,'contribution_threshold',1e-3, ...
    'minimum_genes',1,'max_iterations',8);
defaults.score_options = struct;
defaults.continue_on_error = true;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

if ~isstruct(options.constants) || ~isscalar(options.constants)
    error('ISYMREG:InvalidRefinementOptions','Constant refinement options must be a scalar structure.');
end
if ~isfield(options.constants,'enable')
    options.constants.enable = true;
end
if ~isstruct(options.pruning) || ~isscalar(options.pruning)
    error('ISYMREG:InvalidRefinementOptions','Pruning options must be a scalar structure.');
end
pruning_names = fieldnames(defaults.pruning);
for name_index = 1:numel(pruning_names)
    name = pruning_names{name_index};
    if ~isfield(options.pruning,name) || isempty(options.pruning.(name))
        options.pruning.(name) = defaults.pruning.(name);
    end
end
if ~isstruct(options.score_options) || ~isscalar(options.score_options)
    error('ISYMREG:InvalidRefinementOptions','Candidate scoring options must be a scalar structure.');
end
validateattributes(options.constants.enable,{'logical','numeric'},{'scalar'});
validateattributes(options.pruning.enable,{'logical','numeric'},{'scalar'});
validateattributes(options.continue_on_error,{'logical','numeric'},{'scalar'});
options.constants.enable = logical(options.constants.enable);
options.pruning.enable = logical(options.pruning.enable);
options.continue_on_error = logical(options.continue_on_error);

end

function refinement = build_refinement_record(initial_score,final_score,changed, ...
        failure_message,constant_diagnostics,pruning_diagnostics)

refinement.changed = changed;
refinement.failed = ~isempty(failure_message);
refinement.message = failure_message;
refinement.initial_objective = initial_score.objective;
refinement.final_objective = final_score.objective;
refinement.improvement = initial_score.objective-final_score.objective;
refinement.constants = constant_diagnostics;
refinement.pruning = pruning_diagnostics;

end
