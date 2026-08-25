function [state,diagnostics] = isymreg_update_operator_adaptation(state,lineages,rewards,options)

if nargin < 1 || isempty(state)
    state = struct;
end
if nargin < 2 || isempty(lineages)
    lineages = struct('operator',{},'mutation_type',{});
end
if nargin < 3 || isempty(rewards)
    rewards = zeros(numel(lineages),1);
end
if nargin < 4 || isempty(options)
    options = struct;
end

if ~isstruct(state) || ~isscalar(state)
    error('ISYMREG:InvalidOperatorState','Operator state must be a scalar structure.');
end
options = complete_options(options,state);
state = complete_state(state,options);
if ~isstruct(lineages) || numel(lineages) ~= numel(rewards)
    error('ISYMREG:InvalidOperatorRewards','Lineages and rewards must contain the same number of entries.');
end
if isempty(lineages)
    diagnostics.operator_attempts = zeros(1,numel(state.operator_names));
    diagnostics.mutation_attempts = zeros(1,numel(state.mutation_names));
    diagnostics.operator_batch_reward = zeros(1,numel(state.operator_names));
    diagnostics.mutation_batch_reward = zeros(1,numel(state.mutation_names));
    diagnostics.operator_probabilities = state.operator_probabilities;
    diagnostics.mutation_probabilities = state.mutation_probabilities;
    diagnostics.skipped_lineages = zeros(0,1);
    diagnostics.skipped_count = 0;
    diagnostics.options = options;
    return;
end
validateattributes(rewards,{'numeric'},{'vector','numel',numel(lineages),'real','finite'});
rewards = rewards(:);

operator_attempts = zeros(1,numel(state.operator_names));
operator_reward_sum = zeros(1,numel(state.operator_names));
mutation_attempts = zeros(1,numel(state.mutation_names));
mutation_reward_sum = zeros(1,numel(state.mutation_names));
operator_successes = zeros(1,numel(state.operator_names));
mutation_successes = zeros(1,numel(state.mutation_names));
skipped_lineages = false(numel(lineages),1);

for lineage_index = 1:numel(lineages)
    if ~isfield(lineages(lineage_index),'operator') || ...
            ~isfield(lineages(lineage_index),'mutation_type')
        error('ISYMREG:InvalidLineage','Every lineage requires operator and mutation_type fields.');
    end
    operator = normalize_operator(lineages(lineage_index).operator);
    operator_index = find(strcmp(state.operator_names,operator),1);
    if isempty(operator_index)
        if is_nonadaptive_operator(operator)
            skipped_lineages(lineage_index) = true;
            continue;
        end
        error('ISYMREG:InvalidLineage','Unknown adaptive operator: %s.',operator);
    end
    operator_attempts(operator_index) = operator_attempts(operator_index)+1;
    operator_reward_sum(operator_index) = ...
        operator_reward_sum(operator_index)+rewards(lineage_index);
    operator_successes(operator_index) = operator_successes(operator_index)+ ...
        double(rewards(lineage_index) > 0);

    if strcmp(operator,'mutation')
        mutation_type = lineages(lineage_index).mutation_type;
        validateattributes(mutation_type,{'numeric'},{'scalar','integer','>=',1, ...
            '<=',numel(state.mutation_names)});
        mutation_attempts(mutation_type) = mutation_attempts(mutation_type)+1;
        mutation_reward_sum(mutation_type) = ...
            mutation_reward_sum(mutation_type)+rewards(lineage_index);
        mutation_successes(mutation_type) = mutation_successes(mutation_type)+ ...
            double(rewards(lineage_index) > 0);
    else
        mutation_type = lineages(lineage_index).mutation_type;
        if ~isnumeric(mutation_type) || ~isscalar(mutation_type) || ...
                ~isreal(mutation_type) || mutation_type ~= 0
            error('ISYMREG:InvalidLineage', ...
                'Crossover and reproduction lineages require mutation_type zero.');
        end
    end
end

operator_batch_reward = safe_mean(operator_reward_sum,operator_attempts);
mutation_batch_reward = safe_mean(mutation_reward_sum,mutation_attempts);
if any(operator_attempts)
    state.operator_credit = update_credit(state.operator_credit, ...
        operator_batch_reward,operator_attempts,options.reward_decay);
    state.mutation_credit = update_credit(state.mutation_credit, ...
        mutation_batch_reward,mutation_attempts,options.reward_decay);
    state.operator_probabilities = exponential_update( ...
        state.operator_probabilities,operator_batch_reward,options.learning_rate, ...
        options.minimum_operator_probability);
    if any(mutation_attempts)
        state.mutation_probabilities = exponential_update( ...
            state.mutation_probabilities,mutation_batch_reward,options.learning_rate, ...
            options.minimum_mutation_probability);
    end
end

state.operator_attempts = state.operator_attempts+operator_attempts;
state.mutation_attempts = state.mutation_attempts+mutation_attempts;
state.operator_reward_sum = state.operator_reward_sum+operator_reward_sum;
state.mutation_reward_sum = state.mutation_reward_sum+mutation_reward_sum;
state.operator_successes = state.operator_successes+operator_successes;
state.mutation_successes = state.mutation_successes+mutation_successes;
state.update_count = state.update_count+double(any(operator_attempts));

diagnostics.operator_attempts = operator_attempts;
diagnostics.mutation_attempts = mutation_attempts;
diagnostics.operator_batch_reward = operator_batch_reward;
diagnostics.mutation_batch_reward = mutation_batch_reward;
diagnostics.operator_probabilities = state.operator_probabilities;
diagnostics.mutation_probabilities = state.mutation_probabilities;
diagnostics.skipped_lineages = find(skipped_lineages);
diagnostics.skipped_count = sum(skipped_lineages);
diagnostics.options = options;

end

function options = complete_options(options,state)

if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidOperatorOptions','Operator adaptation options must be a scalar structure.');
end
defaults.learning_rate = 0.2;
defaults.reward_decay = 0.9;
defaults.minimum_operator_probability = state_scalar_default( ...
    state,'minimum_operator_probability',0.02);
defaults.minimum_mutation_probability = state_scalar_default( ...
    state,'minimum_mutation_probability',0.01);
defaults.initial_operator_probabilities = [0.14 0.84 0.02];
defaults.initial_mutation_probabilities = [0.9 0.05 0.05 0 0 0];
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(options,name) || isempty(options.(name))
        options.(name) = defaults.(name);
    end
end

validateattributes(options.learning_rate,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(options.reward_decay,{'numeric'},{'scalar','real','finite','>=',0,'<',1});
validateattributes(options.minimum_operator_probability,{'numeric'},{'scalar','real','finite','nonnegative','<',1/3});
validateattributes(options.minimum_mutation_probability,{'numeric'},{'scalar','real','finite','nonnegative','<',1/6});
options.initial_operator_probabilities = normalize_probabilities( ...
    options.initial_operator_probabilities,3,'operator');
options.initial_mutation_probabilities = normalize_probabilities( ...
    options.initial_mutation_probabilities,6,'mutation');

end

function value = state_scalar_default(state,name,default_value)

value = default_value;
if isfield(state,name) && isnumeric(state.(name)) && ...
        isscalar(state.(name)) && isreal(state.(name)) && ...
        isfinite(state.(name))
    value = double(state.(name));
end

end

function state = complete_state(state,options)

if ~isstruct(state) || ~isscalar(state)
    error('ISYMREG:InvalidOperatorState','Operator state must be a scalar structure.');
end
state.operator_names = canonical_field(state,'operator_names', ...
    {'mutation','crossover','reproduction'});
state.mutation_names = canonical_field(state,'mutation_names', ...
    {'subtree','input','gaussian_constant','zero_constant', ...
    'random_constant','one_constant'});
if ~isequal(state.operator_names,{'mutation','crossover','reproduction'}) || ...
        ~isequal(state.mutation_names,{'subtree','input','gaussian_constant', ...
        'zero_constant','random_constant','one_constant'})
    error('ISYMREG:InvalidOperatorState','Operator names must use the canonical ordering.');
end

state.operator_probabilities = numeric_state_field(state,'operator_probabilities', ...
    options.initial_operator_probabilities,3,true);
state.mutation_probabilities = numeric_state_field(state,'mutation_probabilities', ...
    options.initial_mutation_probabilities,6,true);
state.operator_probabilities = enforce_minimum( ...
    state.operator_probabilities,options.minimum_operator_probability);
state.mutation_probabilities = enforce_minimum( ...
    state.mutation_probabilities,options.minimum_mutation_probability);
state.minimum_operator_probability = options.minimum_operator_probability;
state.minimum_mutation_probability = options.minimum_mutation_probability;
state.operator_credit = numeric_state_field(state,'operator_credit',zeros(1,3),3,false);
state.mutation_credit = numeric_state_field(state,'mutation_credit',zeros(1,6),6,false);
state.operator_attempts = numeric_state_field(state,'operator_attempts',zeros(1,3),3,false);
state.mutation_attempts = numeric_state_field(state,'mutation_attempts',zeros(1,6),6,false);
state.operator_reward_sum = numeric_state_field(state,'operator_reward_sum',zeros(1,3),3,false);
state.mutation_reward_sum = numeric_state_field(state,'mutation_reward_sum',zeros(1,6),6,false);
state.operator_successes = numeric_state_field(state,'operator_successes',zeros(1,3),3,false);
state.mutation_successes = numeric_state_field(state,'mutation_successes',zeros(1,6),6,false);
state.update_count = scalar_state_field(state,'update_count',0);
validate_count_vector(state.operator_attempts,'operator_attempts');
validate_count_vector(state.mutation_attempts,'mutation_attempts');
validate_count_vector(state.operator_successes,'operator_successes');
validate_count_vector(state.mutation_successes,'mutation_successes');

end

function value = canonical_field(state,name,default_value)

if isfield(state,name) && ~isempty(state.(name))
    value = state.(name);
else
    value = default_value;
end

end

function value = numeric_state_field(state,name,default_value,count,probability)

if isfield(state,name) && ~isempty(state.(name))
    value = state.(name);
else
    value = default_value;
end
validateattributes(value,{'numeric'},{'vector','numel',count,'real','finite'});
value = reshape(double(value),1,[]);
if probability
    if any(value < 0)
        error('ISYMREG:InvalidOperatorState','Probabilities cannot be negative.');
    end
    value = normalize_probabilities(value,count,name);
end

end

function value = scalar_state_field(state,name,default_value)

if isfield(state,name) && ~isempty(state.(name))
    value = state.(name);
else
    value = default_value;
end
validateattributes(value,{'numeric'},{'scalar','integer','nonnegative'});

end

function validate_count_vector(value,name)

if any(value < 0) || any(mod(value,1) ~= 0)
    error('ISYMREG:InvalidOperatorState','%s must contain nonnegative integers.',name);
end

end

function means = safe_mean(sums,counts)

means = zeros(size(sums));
available = counts > 0;
means(available) = sums(available)./counts(available);

end

function credit = update_credit(credit,batch_reward,attempts,decay)

credit = decay*credit;
updated = attempts > 0;
credit(updated) = credit(updated)+(1-decay)*batch_reward(updated);

end

function probabilities = exponential_update(probabilities,reward_index,learning_rate,minimum_probability)

centered_reward = reward_index-max(reward_index);
log_weights = log(max(probabilities,realmin('double')))+ ...
    learning_rate*centered_reward;
log_weights = log_weights-max(log_weights);
weights = exp(log_weights);
weights = weights/sum(weights);
count = numel(probabilities);
probabilities = minimum_probability+(1-count*minimum_probability)*weights;
[~,largest_index] = max(probabilities);
probabilities(largest_index) = probabilities(largest_index)+ ...
    (1-sum(probabilities));

end

function probabilities = enforce_minimum(probabilities,minimum_probability)

if any(probabilities < minimum_probability)
    count = numel(probabilities);
    probabilities = minimum_probability+ ...
        (1-count*minimum_probability)*(probabilities/sum(probabilities));
    [~,largest_index] = max(probabilities);
    probabilities(largest_index) = probabilities(largest_index)+ ...
        (1-sum(probabilities));
end

end

function probabilities = normalize_probabilities(probabilities,count,label)

validateattributes(probabilities,{'numeric'},{'vector','numel',count,'real','finite','nonnegative'});
probabilities = reshape(double(probabilities),1,[]);
total = sum(probabilities);
if total <= 0
    error('ISYMREG:InvalidOperatorProbabilities','%s probabilities must contain a positive value.',label);
end
probabilities = probabilities/total;
[~,largest_index] = max(probabilities);
probabilities(largest_index) = probabilities(largest_index)+ ...
    (1-sum(probabilities));

end

function operator = normalize_operator(operator)

if isstring(operator) && isscalar(operator)
    operator = char(operator);
end
if ~ischar(operator) || size(operator,1) ~= 1
    error('ISYMREG:InvalidLineage','Lineage operators must be text scalars.');
end
operator = lower(strtrim(operator));

end

function tf = is_nonadaptive_operator(operator)

tf = ismember(operator,{'annealing','migration','elitism','initialization', ...
    'diversity_recovery'});

end
