function [choice,lineage,state] = isymreg_choose_operator(state,parent_hashes,generation,island_index)

if nargin < 1 || isempty(state)
    state = struct;
end
if nargin < 2
    parent_hashes = {};
end
if nargin < 3 || isempty(generation)
    generation = 0;
end
if nargin < 4 || isempty(island_index)
    island_index = 0;
end

state = complete_state(state);
parent_hashes = normalize_hashes(parent_hashes);
validateattributes(generation,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(island_index,{'numeric'},{'scalar','integer','nonnegative'});

operator_index = sample_probability(state.operator_probabilities);
operator = state.operator_names{operator_index};
mutation_type = 0;
mutation_name = '';
if strcmp(operator,'mutation')
    mutation_type = sample_probability(state.mutation_probabilities);
    mutation_name = state.mutation_names{mutation_type};
end

choice.operator = operator;
choice.operator_index = operator_index;
choice.mutation_type = mutation_type;
choice.mutation_name = mutation_name;
choice.operator_probability = state.operator_probabilities(operator_index);
if mutation_type > 0
    choice.mutation_probability = state.mutation_probabilities(mutation_type);
else
    choice.mutation_probability = 0;
end
lineage = struct('operator',operator,'mutation_type',mutation_type, ...
    'parent_hashes',{parent_hashes},'generation',generation,'island',island_index);

end

function state = complete_state(state)

if ~isstruct(state) || ~isscalar(state)
    error('ISYMREG:InvalidOperatorState','Operator state must be a scalar structure.');
end
defaults.operator_names = {'mutation','crossover','reproduction'};
defaults.operator_probabilities = [0.14 0.84 0.02];
defaults.mutation_names = {'subtree','input','gaussian_constant', ...
    'zero_constant','random_constant','one_constant'};
defaults.mutation_probabilities = [0.9 0.05 0.05 0 0 0];
defaults.minimum_operator_probability = 0.02;
defaults.minimum_mutation_probability = 0.01;
names = fieldnames(defaults);

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(state,name) || isempty(state.(name))
        state.(name) = defaults.(name);
    end
end

if ~isequal(state.operator_names,defaults.operator_names) || ...
        ~isequal(state.mutation_names,defaults.mutation_names)
    error('ISYMREG:InvalidOperatorState','Operator and mutation names must use the canonical ordering.');
end
validateattributes(state.minimum_operator_probability,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',1/3});
validateattributes(state.minimum_mutation_probability,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',1/6});
state.operator_probabilities = normalize_probabilities( ...
    state.operator_probabilities,numel(state.operator_names),'operator');
state.mutation_probabilities = normalize_probabilities( ...
    state.mutation_probabilities,numel(state.mutation_names),'mutation');
state.operator_probabilities = enforce_minimum( ...
    state.operator_probabilities,state.minimum_operator_probability);
state.mutation_probabilities = enforce_minimum( ...
    state.mutation_probabilities,state.minimum_mutation_probability);

end

function index = sample_probability(probabilities)

cumulative = cumsum(probabilities);
cumulative(end) = 1;
index = find(rand < cumulative,1,'first');

end

function probabilities = normalize_probabilities(probabilities,count,label)

validateattributes(probabilities,{'numeric'},{'vector','numel',count,'real','finite','nonnegative'});
probabilities = reshape(double(probabilities),1,[]);
total = sum(probabilities);
if total <= 0
    error('ISYMREG:InvalidOperatorState','%s probabilities must contain a positive value.',label);
end
probabilities = probabilities/total;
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

function hashes = normalize_hashes(hashes)

if isempty(hashes)
    hashes = {};
elseif ischar(hashes)
    hashes = {hashes};
elseif isstring(hashes)
    hashes = cellstr(hashes(:))';
elseif iscell(hashes)
    hashes = reshape(hashes,1,[]);
else
    error('ISYMREG:InvalidParentHashes','Parent hashes must be supplied as text.');
end

normalized = cell(size(hashes));
for hash_index = 1:numel(hashes)
    value = hashes{hash_index};
    if isstring(value) && isscalar(value)
        value = char(value);
    end
    if ~ischar(value) || size(value,1) ~= 1 || isempty(value)
        error('ISYMREG:InvalidParentHashes','Every parent hash must be a nonempty text scalar.');
    end
    normalized{hash_index} = value;
end
hashes = normalized;

end
