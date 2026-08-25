function [record,state,diagnostics] = isymreg_anneal_individual(isr,record,options,state)

if nargin < 3 || isempty(options)
    options = struct;
end
if nargin < 4 || isempty(state)
    state = struct;
end
if ~isstruct(record) || ~isscalar(record) || ~isfield(record,'individual')
    error('ISYMREG:InvalidCandidateRecord','Annealing requires one candidate record with an individual field.');
end
if ~isfield(record,'details') || ~isstruct(record.details) || ...
        ~isscalar(record.details)
    record.details = struct;
end
if ~isfield(record,'lineage')
    record.lineage = empty_lineage;
end
[record.lineage,record.details] = complete_lineage( ...
    record.lineage,record.details);

options = complete_options(options);
state = complete_state(state,options);
score_options = options.score_options;
if ~isfield(score_options,'complexity_weight') || isempty(score_options.complexity_weight)
    score_options.complexity_weight = options.complexity_weight;
end
current_score = isymreg_score_regression_candidate(isr,record.individual,score_options);
if ~current_score.valid
    error('ISYMREG:AnnealingScoreFailed','The initial candidate could not be scored: %s',current_score.message);
end

initial_hash = candidate_hash(isr,record.individual,current_score.coefficients);
if isfield(record,'hash') && ~isempty(record.hash)
    initial_hash = normalize_hash(record.hash);
end
energy_trace = zeros(options.steps+1,1);
temperature_trace = zeros(options.steps,1);
delta_trace = NaN(options.steps,1);
probability_trace = zeros(options.steps,1);
accepted_trace = false(options.steps,1);
valid_trace = false(options.steps,1);
message_trace = cell(options.steps,1);
energy_trace(1) = current_score.objective;
current_individual = current_score.individual;
temperature = max(state.current_temperature,options.minimum_temperature);

for step_index = 1:options.steps
    state.attempted = state.attempted+1;
    temperature_trace(step_index) = temperature;
    try
        proposal = options.proposal_function(isr,current_individual,step_index);
        proposal_score = isymreg_score_regression_candidate(isr,proposal,score_options);
    catch exception
        proposal_score = struct('valid',false,'message',exception.message,'objective',Inf);
    end

    if proposal_score.valid
        valid_trace(step_index) = true;
        delta = proposal_score.objective-current_score.objective;
        delta_trace(step_index) = delta;
        [acceptance_probability,accept] = acceptance_decision(delta,temperature);
        probability_trace(step_index) = acceptance_probability;
        if accept
            accepted_trace(step_index) = true;
            state.accepted = state.accepted+1;
            if delta < 0
                state.improved = state.improved+1;
            end
            current_individual = proposal_score.individual;
            current_score = proposal_score;
        end
    else
        message_trace{step_index} = proposal_score.message;
    end

    energy_trace(step_index+1) = current_score.objective;
    temperature = max(options.minimum_temperature,temperature*options.cooling_rate);
end

state.current_temperature = temperature;
state.last_acceptance_rate = sum(accepted_trace)/max(options.steps,1);
if any(accepted_trace)
    record.individual = current_individual;
    record.hash = candidate_hash(isr,current_individual,current_score.coefficients);
    record.fitness = current_score.objective;
    record.complexity = current_score.complexity;
    record.node_count = isymreg_tree_node_count(current_individual);
    record.coefficients = current_score.coefficients;
    record.constraint_violation = candidate_constraint_violation( ...
        isr,current_score,score_options,options.constraint_weights);
    record.objectives = candidate_objectives( ...
        options.objective_function,current_score,record);
    record.details = updated_details(record,current_score);
    record.pareto_rank = Inf;
    record.crowding_distance = 0;
    record.lineage = annealing_lineage(initial_hash,options.generation,options.island);
end

diagnostics.initial_energy = energy_trace(1);
diagnostics.final_energy = energy_trace(end);
diagnostics.energy_trace = energy_trace;
diagnostics.temperature_trace = temperature_trace;
diagnostics.delta_trace = delta_trace;
diagnostics.acceptance_probability = probability_trace;
diagnostics.accepted = accepted_trace;
diagnostics.valid_proposal = valid_trace;
diagnostics.messages = message_trace;
diagnostics.accepted_count = sum(accepted_trace);
diagnostics.improved_count = sum(accepted_trace & delta_trace < 0);
diagnostics.options = options;

end

function [probability,accept] = acceptance_decision(delta,temperature)

if delta <= 0
    probability = 1;
    accept = true;
elseif temperature <= 0
    probability = 0;
    accept = false;
else
    probability = exp(-delta/temperature);
    probability = min(max(probability,0),1);
    accept = rand < probability;
end

end

function proposal = default_proposal(isr,individual,step_index)

individual = normalize_individual(individual);
gene_index = mod(step_index-1,numel(individual))+1;
individual{gene_index} = isymreg_mutate_tree(individual{gene_index},isr);
proposal = individual;

end

function individual = normalize_individual(individual)

if ischar(individual)
    individual = {individual};
elseif isstring(individual)
    individual = cellstr(individual(:))';
elseif iscell(individual)
    individual = reshape(individual,1,[]);
else
    error('ISYMREG:InvalidIndividual','An individual must contain text gene expressions.');
end
if isempty(individual)
    error('ISYMREG:InvalidIndividual','An individual must contain at least one gene.');
end

end

function options = complete_options(options)

if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidAnnealingOptions','Annealing options must be a scalar structure.');
end
defaults.steps = 5;
defaults.initial_temperature = 0.1;
defaults.cooling_rate = 0.95;
defaults.minimum_temperature = 0;
defaults.complexity_weight = 0;
defaults.proposal_function = @default_proposal;
defaults.objective_function = @default_objectives;
defaults.score_options = struct;
defaults.constraint_weights = [];
defaults.generation = 0;
defaults.island = 0;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.steps,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(options.initial_temperature,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.cooling_rate,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(options.minimum_temperature,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.complexity_weight,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.generation,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(options.island,{'numeric'},{'scalar','integer','nonnegative'});
if ~isa(options.proposal_function,'function_handle')
    error('ISYMREG:InvalidAnnealingOptions','proposal_function must be a function handle.');
end
if ~isa(options.objective_function,'function_handle')
    error('ISYMREG:InvalidAnnealingOptions','objective_function must be a function handle.');
end
if ~isstruct(options.score_options) || ~isscalar(options.score_options)
    error('ISYMREG:InvalidAnnealingOptions','score_options must be a scalar structure.');
end
if ~isempty(options.constraint_weights) && ...
        (~isnumeric(options.constraint_weights) || ...
        ~isvector(options.constraint_weights) || ...
        ~isreal(options.constraint_weights) || ...
        any(~isfinite(options.constraint_weights(:))) || ...
        any(options.constraint_weights(:) < 0) || ...
        sum(options.constraint_weights(:)) <= 0)
    error('ISYMREG:InvalidAnnealingOptions', ...
        'constraint_weights must be empty or a finite nonnegative vector with a positive value.');
end
if options.minimum_temperature > options.initial_temperature
    error('ISYMREG:InvalidAnnealingOptions','minimum_temperature cannot exceed initial_temperature.');
end

end

function state = complete_state(state,options)

if ~isstruct(state) || ~isscalar(state)
    error('ISYMREG:InvalidAnnealingState','Annealing state must be a scalar structure.');
end
defaults.current_temperature = options.initial_temperature;
defaults.attempted = 0;
defaults.accepted = 0;
defaults.improved = 0;
defaults.last_acceptance_rate = 0;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(state,name) || isempty(state.(name))
        state.(name) = defaults.(name);
    end
end

validateattributes(state.current_temperature,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(state.attempted,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(state.accepted,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(state.improved,{'numeric'},{'scalar','integer','nonnegative'});

end

function hash = candidate_hash(isr,individual,coefficients)

hash = isymreg_model_signature(individual,coefficients,isr);

end

function objectives = candidate_objectives(objective_function,score,record)

objectives = objective_function(score,record);
if ~isnumeric(objectives) || ~isvector(objectives) || isempty(objectives) || ...
        ~isreal(objectives) || any(isnan(objectives(:)))
    error('ISYMREG:InvalidAnnealingObjectives', ...
        'objective_function must return a nonempty real numeric vector without NaN values.');
end
objectives = reshape(double(objectives),1,[]);
if isfield(record,'objectives') && ~isempty(record.objectives) && ...
        numel(objectives) ~= numel(record.objectives)
    error('ISYMREG:AnnealingObjectiveCountMismatch', ...
        'The objective builder must preserve the candidate objective count.');
end

end

function objectives = default_objectives(score,~)

objectives = [score.data_loss score.complexity];

end

function violation = candidate_constraint_violation( ...
        isr,score,score_options,constraint_weights)

output_count = size(score.prediction,2);
bounds = repmat([-Inf Inf],output_count,1);
if isfield(isr,'fitness') && isfield(isr.fitness,'constraints') && ...
        isfield(isr.fitness.constraints,'output_bounds') && ...
        ~isempty(isr.fitness.constraints.output_bounds)
    bounds = isr.fitness.constraints.output_bounds;
end
if isfield(score_options,'output_bounds') && ~isempty(score_options.output_bounds)
    bounds = score_options.output_bounds;
end
if isvector(bounds) && numel(bounds) == 2
    bounds = repmat(reshape(bounds,1,2),output_count,1);
end

output_scale = ones(1,output_count);
if isfield(score_options,'output_scale') && ~isempty(score_options.output_scale)
    output_scale = reshape(double(score_options.output_scale),1,[]);
end
lower = bounds(:,1)';
upper = bounds(:,2)';
point_violation = max(lower-score.prediction,0)+ ...
    max(score.prediction-upper,0);
per_output = sqrt(mean((point_violation./output_scale).^2,1));
if isempty(constraint_weights)
    constraint_weights = ones(1,output_count)/output_count;
elseif numel(constraint_weights) ~= output_count || sum(constraint_weights) <= 0
    error('ISYMREG:InvalidConstraintWeights', ...
        'constraint_weights must contain one value per output and at least one positive value.');
else
    constraint_weights = reshape(double(constraint_weights),1,[]);
    constraint_weights = constraint_weights/sum(constraint_weights);
end
violation = sqrt(sum(constraint_weights.*(per_output.^2)));

end

function hash = normalize_hash(hash)

if isstring(hash) && isscalar(hash)
    hash = char(hash);
end
if ~ischar(hash) || size(hash,1) ~= 1 || isempty(hash)
    error('ISYMREG:InvalidCandidateHash','Candidate hashes must be nonempty text scalars.');
end

end

function lineage = annealing_lineage(parent_hash,generation,island)

lineage = struct('operator','annealing','mutation_type',0, ...
    'parent_hashes',{{parent_hash}},'generation',generation,'island',island);

end

function lineage = empty_lineage

lineage = struct('operator','','mutation_type',0,'parent_hashes',{{}}, ...
    'generation',0,'island',0);

end

function [lineage,details] = complete_lineage(lineage,details)

if ~isstruct(lineage) || ~isscalar(lineage)
    lineage = empty_lineage;
    return;
end
template = empty_lineage;
names = fieldnames(template);
original_lineage = lineage;
lineage = template;
for name_index = 1:numel(names)
    name = names{name_index};
    if isfield(original_lineage,name)
        lineage.(name) = original_lineage.(name);
    end
end
extra_names = setdiff(fieldnames(original_lineage),names,'stable');
if ~isempty(extra_names)
    base_names = intersect(fieldnames(original_lineage),names,'stable');
    metadata = original_lineage;
    if ~isempty(base_names)
        metadata = rmfield(metadata,base_names);
    end
    details.previous_lineage_metadata = metadata;
end

end

function details = updated_details(record,score)

if isfield(record,'details') && isstruct(record.details) && isscalar(record.details)
    details = record.details;
else
    details = struct;
end
details.annealing_score = score;
details.requires_population_evaluation = true;

end
