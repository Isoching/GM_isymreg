function partitions = isymreg_dataset_partitions(isr,requested_keys)

if nargin < 2
    requested_keys = [];
end
keys = {'train','validation','test'};
requested = requested_partition_mask(keys,requested_keys,nargin);
model_keys = {'train','val','test'};
titles = {'Training','Validation','Test'};
input_fields = {'xtrain','xval','xtest'};
response_fields = {'ytrain','yval','ytest'};
template = struct('key','','model_key','','title','','input_field','', ...
    'response_field','','inputs',[],'response',[],'input_count',0, ...
    'output_count',0,'available',false,'message','');
partitions = repmat(template,1,numel(keys));

if ~isfield(isr,'userdata') || ~isstruct(isr.userdata)
    for partition_index = 1:numel(keys)
        partitions(partition_index).key = keys{partition_index};
        partitions(partition_index).model_key = model_keys{partition_index};
        partitions(partition_index).title = titles{partition_index};
        partitions(partition_index).input_field = input_fields{partition_index};
        partitions(partition_index).response_field = response_fields{partition_index};
        partitions(partition_index).message = 'No user data structure is stored.';
    end
    return;
end

input_count = [];
output_count = [];

for partition_index = 1:numel(keys)
    partitions(partition_index).key = keys{partition_index};
    partitions(partition_index).model_key = model_keys{partition_index};
    partitions(partition_index).title = titles{partition_index};
    partitions(partition_index).input_field = input_fields{partition_index};
    partitions(partition_index).response_field = response_fields{partition_index};
    if ~requested(partition_index)
        partitions(partition_index).message = ...
            'This dataset partition was not requested.';
        continue;
    end
    if ~isfield(isr.userdata,input_fields{partition_index}) || ...
            ~isfield(isr.userdata,response_fields{partition_index})
        partitions(partition_index).message = ['No ' lower(titles{partition_index}) ' data are stored.'];
        continue;
    end
    inputs = isr.userdata.(input_fields{partition_index});
    response = isr.userdata.(response_fields{partition_index});
    if isempty(inputs) || isempty(response)
        partitions(partition_index).message = ['No ' lower(titles{partition_index}) ' observations are available.'];
        continue;
    end
    if ~isnumeric(inputs) || ~ismatrix(inputs) || ~isnumeric(response) || ...
            ~ismatrix(response)
        partitions(partition_index).message = ['The ' lower(titles{partition_index}) ' data must be numeric arrays.'];
        continue;
    end
    if isvector(response) && size(response,1) ~= size(inputs,1) && ...
            numel(response) == size(inputs,1)
        response = response(:);
    end
    if size(inputs,1) ~= size(response,1)
        partitions(partition_index).message = ['The ' lower(titles{partition_index}) ' input and response sizes do not match.'];
        continue;
    end
    if any(~isfinite(inputs(:))) || any(~isfinite(response(:))) || ...
            ~isreal(inputs) || ~isreal(response)
        partitions(partition_index).message = ['The ' lower(titles{partition_index}) ' data contain invalid values.'];
        continue;
    end
    if isempty(input_count)
        input_count = size(inputs,2);
    elseif size(inputs,2) ~= input_count
        partitions(partition_index).message = ['The ' lower(titles{partition_index}) ' input column count is inconsistent.'];
        continue;
    end
    if isempty(output_count)
        output_count = size(response,2);
    elseif size(response,2) ~= output_count
        partitions(partition_index).message = ['The ' lower(titles{partition_index}) ' response column count is inconsistent.'];
        continue;
    end
    partitions(partition_index).inputs = inputs;
    partitions(partition_index).response = response;
    partitions(partition_index).input_count = size(inputs,2);
    partitions(partition_index).output_count = size(response,2);
    partitions(partition_index).available = true;
end

end

function requested = requested_partition_mask(keys,requested_keys,input_count)

if input_count < 2 || isempty(requested_keys)
    requested = true(size(keys));
    return;
end
if ischar(requested_keys)
    requested_keys = {requested_keys};
elseif isstring(requested_keys)
    requested_keys = cellstr(requested_keys(:))';
elseif iscell(requested_keys)
    requested_keys = reshape(requested_keys,1,[]);
else
    error('ISYMREG:InvalidDatasetPartitionRequest', ...
        'Requested dataset partitions must be supplied as text.');
end
for key_index = 1:numel(requested_keys)
    value = requested_keys{key_index};
    if isstring(value) && isscalar(value)
        value = char(value);
    end
    if ~ischar(value) || size(value,1) ~= 1
        error('ISYMREG:InvalidDatasetPartitionRequest', ...
            'Every requested dataset partition must be a text scalar.');
    end
    requested_keys{key_index} = lower(strtrim(value));
end
if any(~ismember(requested_keys,keys))
    error('ISYMREG:UnknownDatasetPartition', ...
        'Requested dataset partitions must be train, validation, or test.');
end
requested = ismember(keys,requested_keys);

end
