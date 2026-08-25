function combined = isymreg_concatenate_populations(varargin)

if nargin == 1 && iscell(varargin{1})
    sources = varargin{1};
else
    sources = varargin;
end
if isempty(sources)
    error('ISYMREG:MissingPopulationSnapshots','At least one population snapshot is required.');
end

snapshots = cell(size(sources));
component_sizes = zeros(size(sources));
all_fields = {};
for source_index = 1:numel(sources)
    snapshots{source_index} = isymreg_normalize_population_snapshot(sources{source_index},false);
    component_sizes(source_index) = numel(snapshots{source_index}.records);
    all_fields = union(all_fields,fieldnames(snapshots{source_index}.records),'stable');
end
validate_metadata(snapshots);

records = struct([]);
for source_index = 1:numel(snapshots)
    source_records = align_fields(snapshots{source_index}.records,all_fields);
    if isempty(records)
        records = source_records;
    else
        records = [records;source_records];
    end
end

combined = snapshots{1};
combined.records = records;
combined.source = 'isymreg_concatenate_populations';
combined.component_sizes = component_sizes;
combined.component_sources = cellfun(@(snapshot) snapshot.source,snapshots,'UniformOutput',false);
combined = remove_field_if_present(combined,'selection_indices');
combined = isymreg_normalize_population_snapshot(combined,false);

end

function validate_metadata(snapshots)

reference = snapshots{1};
for snapshot_index = 2:numel(snapshots)
    candidate = snapshots{snapshot_index};
    if ~isequal(reference.objective_names,candidate.objective_names) || ...
            ~isequal(reference.objective_directions,candidate.objective_directions) || ...
            ~isequal(reference.objectives_normalized,candidate.objectives_normalized)
        error('ISYMREG:PopulationObjectiveMismatch', ...
            'Population snapshots must use identical objective definitions.');
    end
    if ~schemas_compatible(reference.aligned_schema,candidate.aligned_schema)
        error('ISYMREG:PopulationSchemaMismatch', ...
            'Population snapshots must use identical aligned-field schemas.');
    end
end

end

function compatible = schemas_compatible(first,second)

if numel(first) ~= numel(second)
    compatible = false;
    return;
end
first_keys = schema_keys(first);
second_keys = schema_keys(second);
[first_keys,first_order] = sort(first_keys);
[second_keys,second_order] = sort(second_keys);
if ~isequal(first_keys,second_keys)
    compatible = false;
    return;
end
compatible = true;
for schema_index = 1:numel(first_order)
    first_item = first(first_order(schema_index));
    second_item = second(second_order(schema_index));
    if ~strcmp(first_item.kind,second_item.kind) || ...
            ~strcmp(first_item.value_class,second_item.value_class) || ...
            ~isequal(schema_trailing_size(first_item),schema_trailing_size(second_item))
        compatible = false;
        return;
    end
end

end

function keys = schema_keys(schema)

keys = cell(numel(schema),1);
for schema_index = 1:numel(schema)
    keys{schema_index} = [schema(schema_index).owner char(0) schema(schema_index).name];
end

end

function trailing_size = schema_trailing_size(item)

if ismember(item.kind,{'numeric_rows','cell_rows','char_rows'})
    original_size = item.original_size;
    trailing_size = original_size(2:end);
else
    trailing_size = [];
end

end

function records = align_fields(records,names)

for name_index = 1:numel(names)
    name = names{name_index};
    if ~isfield(records,name)
        [records.(name)] = deal([]);
    end
end
records = orderfields(records,names);

end

function value = remove_field_if_present(value,name)

if isfield(value,name)
    value = rmfield(value,name);
end

end
