function isr = isymreg_apply_population_refinement(isr)

settings = isr.evolution.refinement;
summary = empty_summary(isr.state.count-1);
if ~settings.enable || ~isymreg_is_regression_fitness(isr) || ...
        mod(isr.state.count-1,settings.interval) ~= 0
    isr = store_summary(isr,summary);
    return
end
if isfield(isr.userdata,'bootSample') && isr.userdata.bootSample
    summary.skipped_reason = 'Refinement is disabled for bootstrap-resampled fitness.';
    isr = store_summary(isr,summary);
    return
end

valid_indices = find(isfinite(isr.fitness.values(:)));
if isempty(valid_indices)
    summary.skipped_reason = 'No finite training candidates were available.';
    isr = store_summary(isr,summary);
    return
end

candidate_count = max(settings.minimum_candidates, ...
    ceil(settings.fraction*numel(valid_indices)));
candidate_count = min([candidate_count settings.maximum_candidates numel(valid_indices)]);
candidate_indices = select_candidates(isr,valid_indices,candidate_count);
summary.candidate_indices = candidate_indices(:)';
summary.candidate_count = numel(candidate_indices);
summary.attempted_count = numel(candidate_indices);
summary.records = repmat(empty_record,1,numel(candidate_indices));

for candidate_position = 1:numel(candidate_indices)
    population_index = candidate_indices(candidate_position);
    initial_fitness = isr.fitness.values(population_index);
    candidate_record = struct;
    candidate_record.individual = isr.pop{population_index};
    candidate_record.population_index = population_index;
    options = refinement_options(settings);
    try
        [refined_records,local_summary] = ...
            isymreg_refine_population(isr,candidate_record,options);
        refined = refined_records(1);
        candidate_fitness = refined.evaluation.objective;
        tolerance = 1e-12*max(1,abs(initial_fitness));
        allowed_loss = settings.maximum_relative_loss*max(abs(initial_fitness),eps);
        accepted = refined.refinement.changed && refined.evaluation.valid && ...
            candidate_fitness <= initial_fitness+allowed_loss+tolerance;
        if accepted
            isr.pop{population_index} = refined.individual;
            isr.fitness.values(population_index) = candidate_fitness;
            isr.fitness.returnvalues{population_index} = refined.coefficients;
            if isr.fitness.complexityMeasure
                isr.fitness.complexity(population_index) = refined.complexity;
            else
                isr.fitness.complexity(population_index) = ...
                    isymreg_tree_node_count(refined.individual);
            end
            if isfield(isr.fitness,'cache') && ...
                    isr.fitness.cache.isKey(uint32(population_index))
                remove(isr.fitness.cache,uint32(population_index));
            end
            isr = invalidate_refined_metadata(isr);
            summary.accepted_count = summary.accepted_count+1;
            summary.constant_optimization_count = ...
                summary.constant_optimization_count+local_summary.constant_optimization_count;
            summary.pruned_count = summary.pruned_count+local_summary.pruned_count;
            summary.removed_gene_count = ...
                summary.removed_gene_count+local_summary.total_removed_genes;
        else
            summary.rejected_count = summary.rejected_count+1;
        end
        summary.records(candidate_position) = record_summary( ...
            population_index,initial_fitness,candidate_fitness,accepted,refined.refinement.message);
    catch exception
        summary.failed_count = summary.failed_count+1;
        summary.records(candidate_position) = record_summary( ...
            population_index,initial_fitness,Inf,false,exception.message);
    end
end

isr = store_summary(isr,summary);

end

function indices = select_candidates(isr,valid_indices,candidate_count)

fitness = isr.fitness.values(valid_indices);
if ~isr.fitness.minimisation
    fitness = -fitness;
end
complexity = isr.fitness.complexity(valid_indices);
[~,order] = sortrows([fitness complexity valid_indices],[1 2 3]);
indices = valid_indices(order(1:candidate_count));

end

function options = refinement_options(settings)

options.constants = settings.constants;
options.pruning = settings.pruning;
options.continue_on_error = false;
options.score_options = struct;

end

function summary = empty_summary(generation)

summary = struct('generation',generation,'candidate_indices',[], ...
    'candidate_count',0,'attempted_count',0,'accepted_count',0, ...
    'rejected_count',0,'failed_count',0,'constant_optimization_count',0, ...
    'pruned_count',0,'removed_gene_count',0,'skipped_reason','', ...
    'records',repmat(empty_record,1,0));

end

function record = empty_record

record = struct('population_index',0,'initial_fitness',Inf, ...
    'candidate_fitness',Inf,'accepted',false,'message','');

end

function record = record_summary(index,initial_fitness,candidate_fitness,accepted,message)

record = struct('population_index',index,'initial_fitness',initial_fitness, ...
    'candidate_fitness',candidate_fitness,'accepted',accepted,'message',message);

end

function isr = store_summary(isr,summary)

if ~isfield(isr.results,'refinement') || isempty(isr.results.refinement)
    isr.results.refinement = summary;
else
    isr.results.refinement(end+1,1) = summary;
end
isr.state.refinement = summary;

end

function isr = invalidate_refined_metadata(isr)

fitness_fields = {'objectives','objective_names','objective_directions', ...
    'objectives_normalized','constraint_violation', ...
    'external_constraint_violation','violation','violations','hash', ...
    'hashes','model_hash','model_hashes','population_hash', ...
    'population_hashes','lineage','pareto_rank','rank','crowding', ...
    'crowding_distance','nodecount','node_count','physical_violation', ...
    'physical_diagnostics','output_bound_violation','r2train','r2val', ...
    'r2test','fold_errors','diagnostics','metadata'};
fitness_fields = fitness_fields(:);
names = fieldnames(isr.fitness);
protected = {'about','minimisation','fitfun','terminate','terminate_value', ...
    'regression','constraints','physical','complexityMeasure','label', ...
    'values','returnvalues','complexity','cache'};
if isfield(isr,'state') && isstruct(isr.state) && ...
        isfield(isr.state,'run_baseline') && ...
        isstruct(isr.state.run_baseline) && ...
        isfield(isr.state.run_baseline,'fitness_configuration_fields')
    protected = union(protected, ...
        isr.state.run_baseline.fitness_configuration_fields,'stable');
end
population_size = numel(isr.pop);
for name_index = 1:numel(names)
    name = names{name_index};
    if startsWith(name,'physical_') || startsWith(name,'objective_') || ...
            startsWith(name,'population_') || startsWith(name,'r2') || ...
            contains(name,'violation') || contains(name,'crowding') || ...
            contains(name,'pareto_rank') || contains(name,'lineage') || ...
            endsWith(name,'_hash') || endsWith(name,'_hashes') || ...
            contains(name,'diagnostic')
        fitness_fields{end+1,1} = name;
    elseif ~ismember(name,protected) && ...
            is_population_aligned(isr.fitness.(name),population_size)
        fitness_fields{end+1,1} = name;
    end
end
fitness_fields = unique(fitness_fields,'stable');
fitness_fields = fitness_fields(isfield(isr.fitness,fitness_fields));
if ~isempty(fitness_fields)
    isr.fitness = rmfield(isr.fitness,fitness_fields);
end
if isfield(isr,'state') && isstruct(isr.state)
    state_fields = {'population_hashes','population_lineage', ...
        'population_details'};
    state_fields = state_fields(isfield(isr.state,state_fields));
    if ~isempty(state_fields)
        isr.state = rmfield(isr.state,state_fields);
    end
end

end

function aligned = is_population_aligned(value,population_size)

aligned = false;
if population_size < 1
    return
end
if isnumeric(value) || islogical(value) || iscell(value) || isstring(value)
    aligned = (isvector(value) && numel(value) == population_size) || ...
        (~isvector(value) && size(value,1) == population_size);
elseif isstruct(value)
    aligned = numel(value) == population_size;
elseif ischar(value)
    aligned = size(value,1) == population_size;
end

end
