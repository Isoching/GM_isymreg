function merged = isymreg_merge_hall_of_fame(first,second,minimisation,tolerance)

if nargin < 4
    tolerance = 1e-12;
end

merged = first;
merged.entries = normalize_entries(merged.entries);
second.entries = normalize_entries(second.entries);
if ~isempty(second.entries)
    if isempty(merged.entries)
        merged.entries = repmat(second.entries(1),0,1);
    end
    second.entries = orderfields(second.entries,fieldnames(merged.entries));
end
merged.total_seen = first.total_seen + second.total_seen;
merged.valid_seen = first.valid_seen + second.valid_seen;
merged.duplicate_count = first.duplicate_count + second.duplicate_count;
merged.unique_seen = first.unique_seen;
merged.truncated = first.truncated || second.truncated;

signature_index = containers.Map('KeyType','char','ValueType','double');
for entry_index = 1:numel(merged.entries)
    signature_index(entry_key(merged.entries(entry_index))) = entry_index;
end

for entry_index = 1:numel(second.entries)
    entry = second.entries(entry_index);
    key = entry_key(entry);
    if isKey(signature_index,key)
        merged.duplicate_count = merged.duplicate_count + 1;
        continue;
    end
    merged.entries(end+1,1) = entry;
    merged.unique_seen = merged.unique_seen + 1;
    signature_index(key) = numel(merged.entries);
end

merged.max_entries = min(first.max_entries,second.max_entries);
if isfinite(merged.max_entries) && numel(merged.entries) > merged.max_entries
    merged.entries = truncate_entries( ...
        merged.entries,merged.max_entries,minimisation,tolerance);
    merged.truncated = true;
end

end

function entries = truncate_entries(entries,max_entries,minimisation,tolerance)

fitness = [entries.training_fitness]';
if ~minimisation
    fitness = -fitness;
end
complexity = [entries.complexity]';
violation = [entries.constraint_violation]';
violation(~isfinite(violation)) = Inf;
infeasible = violation > tolerance;
primary = fitness;
secondary = complexity;
tertiary = violation;
primary(infeasible) = violation(infeasible);
secondary(infeasible) = fitness(infeasible);
tertiary(infeasible) = complexity(infeasible);
runs = reshape(arrayfun(@(entry) entry.provenance.run,entries),[],1);
generations = reshape(arrayfun(@(entry) entry.provenance.generation,entries),[],1);
population_indices = reshape( ...
    arrayfun(@(entry) entry.provenance.population_index,entries),[],1);
signatures = reshape({entries.signature},[],1);
[~,lexical_order] = sort(signatures);
lexical_rank = zeros(numel(entries),1);
lexical_rank(lexical_order) = 1:numel(entries);
[~,order] = sortrows([infeasible primary secondary tertiary runs generations ...
    population_indices lexical_rank],1:8);
entries = entries(order(1:max_entries));

end

function entries = normalize_entries(entries)

if ~isempty(entries) && ~isfield(entries,'canonical_identity')
    [entries.canonical_identity] = deal('');
end
if ~isempty(entries) && ~isfield(entries,'constraint_violation')
    [entries.constraint_violation] = deal(0);
end
if ~isempty(entries) && ~isfield(entries,'base_constraint_violation')
    values = num2cell(reshape([entries.constraint_violation],1,[]));
    [entries.base_constraint_violation] = values{:};
end
if ~isempty(entries) && ~isfield(entries,'complexity_constraint_violation')
    [entries.complexity_constraint_violation] = deal(0);
end
if ~isempty(entries) && ~isfield(entries,'complexity_constraint_limit')
    [entries.complexity_constraint_limit] = deal(Inf);
end
if ~isempty(entries) && ~isfield(entries,'physical')
    [entries.physical] = deal(struct);
end

end

function key = entry_key(entry)

key = [entry.signature char(31) entry.canonical_identity];

end
