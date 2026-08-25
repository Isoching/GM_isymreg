function subset = isymreg_subset_population(snapshot,indices)

snapshot = isymreg_normalize_population_snapshot(snapshot,false);
population_size = numel(snapshot.records);
if islogical(indices)
    if ~isvector(indices) || numel(indices) ~= population_size
        error('ISYMREG:InvalidPopulationIndices', ...
            'A logical population index must contain one value per candidate.');
    end
    indices = find(indices);
elseif isnumeric(indices)
    if ~isvector(indices) || isempty(indices) || ~isreal(indices) || ...
            any(~isfinite(indices(:))) || any(indices(:) < 1) || ...
            any(indices(:) > population_size) || any(mod(indices(:),1) ~= 0)
        error('ISYMREG:InvalidPopulationIndices','Population indices must identify available candidates.');
    end
    indices = reshape(double(indices),[],1);
else
    error('ISYMREG:InvalidPopulationIndices','Population indices must be numeric or logical.');
end
if isempty(indices)
    error('ISYMREG:EmptyPopulationSubset','A population subset must contain at least one candidate.');
end

subset = snapshot;
subset.records = reshape(snapshot.records(indices),[],1);
subset.source = 'isymreg_subset_population';
subset.parent_source = snapshot.source;
subset.selection_indices = indices;
subset = isymreg_normalize_population_snapshot(subset,false);

end
