function [isr,population,lineage] = isymreg_apply_diversity_recovery( ...
        isr,population,lineage,offspring_count,offspring_islands)

if nargin < 5 || isempty(offspring_islands)
    offspring_islands = ones(offspring_count,1);
end
if ~isr.evolution.diversity_recovery.enable || ...
        ~isfield(isr.state,'diversity_recovery') || ...
        ~isfield(isr.state.diversity_recovery,'pending_replacements') || ...
        isr.state.diversity_recovery.pending_replacements < 1 || ...
        offspring_count < 1
    return;
end

settings = isr.evolution.diversity_recovery;
state = isr.state.diversity_recovery;
requested = min(offspring_count,state.pending_replacements);
indices = replacement_indices(offspring_count,requested);
registry = isymreg_build_function_registry(isr);
seen = existing_structures(isr,population,indices,registry);
feature_order = input_coverage_order(isr,isr.pop);
feature_seed_count = min(requested, ...
    ceil(settings.feature_seed_fraction*requested));
duplicate_retries = 0;
unique_applied = 0;
feature_seeded_applied = 0;
discard_count = 0;
for replacement_index = 1:numel(indices)
    population_index = indices(replacement_index);
    candidate = [];
    candidate_signature = '';
    unique_candidate = false;
    feature_seeded_candidate = false;
    for attempt_index = 1:settings.duplicate_attempts
        if replacement_index <= feature_seed_count && ...
                attempt_index <= max(1,numel(feature_order))
            [candidate,feature_seeded_candidate] = ...
                incumbent_feature_candidate( ...
                isr,feature_order,replacement_index+attempt_index-1);
        else
            candidate = isymreg_generate_individual(isr);
            feature_seeded_candidate = false;
        end
        [isr,discard,discard_count] = isymreg_check_evolution_rules( ...
            isr,{candidate},discard_count);
        if discard
            continue;
        end
        candidate_signature = safe_structural_signature( ...
            isr,candidate,registry);
        if ~isKey(seen,candidate_signature)
            unique_candidate = true;
            break;
        end
        duplicate_retries = duplicate_retries+1;
    end
    while isempty(candidate_signature)
        candidate = isymreg_generate_individual(isr);
        feature_seeded_candidate = false;
        [isr,discard,discard_count] = isymreg_check_evolution_rules( ...
            isr,{candidate},discard_count);
        if ~discard
            candidate_signature = safe_structural_signature( ...
                isr,candidate,registry);
        end
    end
    population{population_index} = candidate;
    seen(candidate_signature) = true;
    unique_applied = unique_applied+double(unique_candidate);
    feature_seeded_applied = feature_seeded_applied+ ...
        double(feature_seeded_candidate);
    lineage{population_index} = struct( ...
        'operator','diversity_recovery','mutation_type',0, ...
        'parent_hashes',{{}},'generation',isr.state.count-1, ...
        'island',offspring_islands(population_index));
end

[isr,reset_fraction] = reset_operator_probabilities(isr,settings);
[isr,complexity_floor,complexity_until] = ...
    relax_complexity_limit(isr,settings);
state.pending_replacements = 0;
state.applied_replacements = state.applied_replacements+numel(indices);
state.last_applied_generation = isr.state.count-1;
state.last_applied_indices = reshape(indices,[],1);
state.operator_reset_count = state_value(state,'operator_reset_count',0)+ ...
    double(reset_fraction > 0);
state.complexity_relaxation_count = ...
    state_value(state,'complexity_relaxation_count',0)+ ...
    double(isfinite(complexity_floor));
state.feature_seeded_replacements = ...
    state_value(state,'feature_seeded_replacements',0)+ ...
    feature_seeded_applied;
isr.state.diversity_recovery = state;
application = struct('generation',isr.state.count-1, ...
    'requested',requested,'applied',numel(indices), ...
    'indices',reshape(indices,[],1),'unique_applied',unique_applied, ...
    'feature_seeded_applied',feature_seeded_applied, ...
    'duplicate_retries',duplicate_retries, ...
    'operator_reset_fraction',reset_fraction, ...
    'complexity_floor',complexity_floor, ...
    'complexity_until_generation',complexity_until);
if ~isfield(isr.results,'diversity_recovery') || ...
        ~isstruct(isr.results.diversity_recovery)
    isr.results.diversity_recovery = struct('history',repmat( ...
        empty_monitor(),0,1),'latest',struct, ...
        'applications',application);
else
    if ~isfield(isr.results.diversity_recovery,'applications')
        isr.results.diversity_recovery.applications = ...
            repmat(application,0,1);
    end
    isr.results.diversity_recovery.applications(end+1,1) = application;
end

end

function order = input_coverage_order(isr,population)

input_count = isr.nodes.inputs.num_inp;
frequency = zeros(input_count,1);
for population_index = 1:numel(population)
    frequency = frequency+reshape(isymreg_scan_gene_inputs( ...
        population{population_index},input_count),[],1);
end
[~,order] = sortrows([frequency (1:input_count)'],[1 2]);

end

function [candidate,seeded] = incumbent_feature_candidate( ...
        isr,feature_order,variant_index)

seeded = false;
if isempty(feature_order) || ~isfield(isr.results,'best') || ...
        ~isfield(isr.results.best,'individual') || ...
        ~iscell(isr.results.best.individual) || ...
        isempty(isr.results.best.individual)
    candidate = isymreg_generate_individual(isr);
    return;
end
candidate = reshape(isr.results.best.individual,1,[]);
input_count = isr.nodes.inputs.num_inp;
present = isymreg_scan_gene_inputs(candidate,input_count) > 0;
start_index = mod(variant_index-1,numel(feature_order))+1;
rotated = feature_order([start_index:end 1:start_index-1]);
missing = rotated(~present(rotated));
if isempty(missing)
    target_input = rotated(1);
else
    target_input = missing(1);
end
target_gene = ['x' num2str(target_input)];
maximum_genes = isr.genes.max_genes;
if ~isr.genes.multigene
    maximum_genes = 1;
end
if numel(candidate) < maximum_genes
    candidate{end+1} = target_gene;
else
    drop_order = weak_gene_order(isr,numel(candidate));
    cycle_index = floor((variant_index-1)/max(1,numel(feature_order)));
    drop_index = drop_order(mod(cycle_index,numel(drop_order))+1);
    candidate{drop_index} = target_gene;
end
if numel(unique(candidate)) ~= numel(candidate)
    candidate = isymreg_generate_individual(isr);
    return;
end
seeded = true;

end

function order = weak_gene_order(isr,gene_count)

strength = ones(gene_count,1);
if isfield(isr.results.best,'returnvalues')
    coefficients = isr.results.best.returnvalues;
    if iscell(coefficients) && isscalar(coefficients)
        coefficients = coefficients{1};
    end
    if isnumeric(coefficients) && ismatrix(coefficients) && ...
            size(coefficients,1) == gene_count+1 && ...
            all(isfinite(coefficients(:)))
        strength = max(abs(coefficients(2:end,:)),[],2);
    end
end
[~,order] = sortrows([strength (1:gene_count)'],[1 2]);

end

function indices = replacement_indices(population_size,count)

if count == 1
    indices = ceil(population_size/2);
else
    indices = unique(round(linspace(1,population_size,count)),'stable');
end
if numel(indices) < count
    missing = setdiff(1:population_size,indices,'stable');
    indices = [indices missing(1:count-numel(indices))];
end
indices = sort(indices);

end

function seen = existing_structures(isr,population,replaced,registry)

seen = containers.Map('KeyType','char','ValueType','logical');
kept = setdiff(1:numel(population),replaced,'stable');
for population_index = kept
    signature = safe_structural_signature( ...
        isr,population{population_index},registry);
    seen(signature) = true;
end

end

function signature = safe_structural_signature(isr,individual,registry)

try
    signature = isymreg_structural_signature(isr,individual,registry);
catch
    genes = sort(reshape(individual,1,[]));
    parts = cell(1,numel(genes));
    for gene_index = 1:numel(genes)
        gene = genes{gene_index};
        parts{gene_index} = [sprintf('%d:',numel(gene)) gene];
    end
    signature = ['raw:' isymreg_hash_bytes(strjoin(parts,'|'))];
end

end

function [isr,fraction] = reset_operator_probabilities(isr,settings)

fraction = settings.operator_reset_fraction;
if fraction <= 0 || ~isfield(isr.state,'run_baseline') || ...
        ~isfield(isr.state.run_baseline,'operators')
    fraction = 0;
    return;
end
baseline = isr.state.run_baseline.operators;
target_operator = [baseline.p_mutate baseline.p_cross baseline.p_direct];
target_operator = target_operator/sum(target_operator);
current_operator = [isr.operators.mutation.p_mutate ...
    isr.operators.crossover.p_cross isr.operators.directrepro.p_direct];
current_operator = current_operator/sum(current_operator);
operator_probabilities = ...
    (1-fraction)*current_operator+fraction*target_operator;
target_mutation = baseline.mutate_par/sum(baseline.mutate_par);
current_mutation = isr.operators.mutation.mutate_par;
current_mutation = current_mutation/sum(current_mutation);
mutation_probabilities = ...
    (1-fraction)*current_mutation+fraction*target_mutation;
isr.operators.mutation.p_mutate = operator_probabilities(1);
isr.operators.crossover.p_cross = operator_probabilities(2);
isr.operators.directrepro.p_direct = operator_probabilities(3);
isr.operators.mutation.mutate_par = mutation_probabilities;
isr.operators.mutation.cumsum_mutate_par = cumsum(mutation_probabilities);
if isfield(isr.state,'operator_adaptation')
    adaptive = isr.state.operator_adaptation;
    adaptive.operator_probabilities = operator_probabilities;
    adaptive.mutation_probabilities = mutation_probabilities;
    adaptive.operator_credit = (1-fraction)*adaptive.operator_credit;
    adaptive.mutation_credit = (1-fraction)*adaptive.mutation_credit;
    isr.state.operator_adaptation = adaptive;
end

end

function [isr,floor_value,until_generation] = ...
        relax_complexity_limit(isr,settings)

floor_value = Inf;
until_generation = NaN;
if settings.complexity_relax_generations < 1 || ...
        ~isr.evolution.complexity_control.enable || ...
        ~isfield(isr.state,'complexity_control')
    return;
end
control = isr.state.complexity_control;
best_complexity = state_value(control,'best_complexity',0);
if isfield(isr.results,'best') && ...
        isfield(isr.results.best,'complexity') && ...
        isnumeric(isr.results.best.complexity) && ...
        isscalar(isr.results.best.complexity) && ...
        isfinite(isr.results.best.complexity)
    best_complexity = max(best_complexity,isr.results.best.complexity);
end
candidate_floor = best_complexity+settings.complexity_margin;
if isfield(control,'soft_limit') && isnumeric(control.soft_limit) && ...
        isscalar(control.soft_limit) && ~isnan(control.soft_limit)
    candidate_floor = max(candidate_floor,control.soft_limit);
end
candidate_floor = min( ...
    candidate_floor,isr.evolution.complexity_control.maximum_limit);
floor_value = candidate_floor;
until_generation = isr.state.count-1+ ...
    settings.complexity_relax_generations-1;
if isfield(control,'recovery_floor') && ...
        isfinite(control.recovery_floor) && ...
        isfield(control,'recovery_until_generation') && ...
        control.recovery_until_generation >= isr.state.count-1
    floor_value = max(floor_value,control.recovery_floor);
    until_generation = max( ...
        until_generation,control.recovery_until_generation);
end
control.soft_limit = max(control.soft_limit,floor_value);
control.smoothed_target = max(control.smoothed_target,floor_value);
control.recovery_floor = floor_value;
control.recovery_until_generation = until_generation;
isr.state.complexity_control = control;

end

function value = state_value(state,name,default_value)

value = default_value;
if isfield(state,name) && isnumeric(state.(name)) && ...
        isscalar(state.(name)) && isreal(state.(name)) && ...
        isfinite(state.(name))
    value = double(state.(name));
end

end

function diagnostics = empty_monitor

diagnostics = struct('generation',0,'population_size',0, ...
    'unique_count',0,'unique_fraction',0,'previous_best_fitness',NaN, ...
    'best_fitness',NaN,'improvement_known',false,'improved',false, ...
    'stagnation_count',0,'low_diversity',false,'stagnated',false, ...
    'cooled_down',false,'event_available',false,'triggered',false, ...
    'allow_trigger',false,'replacement_count',0,'event_count',0, ...
    'options',struct);

end
