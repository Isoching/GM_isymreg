function options = isymreg_regression_output_options(isr,output_count,overrides)

if nargin < 3 || isempty(overrides)
    overrides = struct;
end
validateattributes(output_count,{'numeric'}, ...
    {'scalar','integer','positive','finite'});
if ~isstruct(overrides) || ~isscalar(overrides)
    error('ISYMREG:InvalidOutputOptions', ...
        'Output option overrides must be a scalar structure.');
end

weights = ones(1,output_count)/output_count;
scale = ones(1,output_count);
names = configured_output_names(isr,output_count);
if isfield(isr,'fitness') && isstruct(isr.fitness) && ...
        isfield(isr.fitness,'regression') && ...
        isstruct(isr.fitness.regression)
    regression = isr.fitness.regression;
    if isfield(regression,'output_weights') && ...
            ~isempty(regression.output_weights)
        weights = regression.output_weights;
    end
    if isfield(regression,'output_scale') && ...
            ~isempty(regression.output_scale)
        scale = regression.output_scale;
    end
    if isfield(regression,'output_names') && ...
            ~isempty(regression.output_names)
        names = regression.output_names;
    end
end
if isfield(overrides,'output_weights') && ~isempty(overrides.output_weights)
    weights = overrides.output_weights;
end
if isfield(overrides,'output_scale') && ~isempty(overrides.output_scale)
    scale = overrides.output_scale;
end
if isfield(overrides,'output_names') && ~isempty(overrides.output_names)
    names = overrides.output_names;
end

weights = normalize_vector(weights,output_count,'output_weights',false);
if sum(weights) <= 0
    error('ISYMREG:InvalidOutputWeights', ...
        'At least one output weight must be positive.');
end
weights = weights/sum(weights);
scale = normalize_vector(scale,output_count,'output_scale',true);
names = normalize_names(names,output_count);

options.output_count = output_count;
options.output_weights = weights;
options.output_scale = scale;
options.output_names = names;
options.output_name = names{1};

end

function values = normalize_vector(values,count,name,positive)

if isnumeric(values) && isscalar(values) && count > 1
    values = repmat(values,1,count);
end
if ~isnumeric(values) || ~isvector(values) || numel(values) ~= count || ...
        ~isreal(values) || any(~isfinite(values(:)))
    error('ISYMREG:InvalidOutputOptions', ...
        '%s must contain one finite real value per output.',name);
end
values = reshape(double(values),1,[]);
if positive
    invalid = any(values <= 0);
else
    invalid = any(values < 0);
end
if invalid
    error('ISYMREG:InvalidOutputOptions', ...
        '%s contains invalid values.',name);
end

end

function names = configured_output_names(isr,count)

names = {};
if isfield(isr,'userdata') && isstruct(isr.userdata) && ...
        isfield(isr.userdata,'output_names') && ...
        ~isempty(isr.userdata.output_names)
    names = isr.userdata.output_names;
elseif isfield(isr,'nodes') && isstruct(isr.nodes) && ...
        isfield(isr.nodes,'output') && isstruct(isr.nodes.output)
    if isfield(isr.nodes.output,'names') && ~isempty(isr.nodes.output.names)
        names = isr.nodes.output.names;
    elseif isfield(isr.nodes.output,'name') && ~isempty(isr.nodes.output.name)
        names = isr.nodes.output.name;
    end
end
if isempty(names)
    if count == 1
        names = {'y'};
    else
        names = arrayfun(@(index) ['y' num2str(index)], ...
            1:count,'UniformOutput',false);
    end
end

end

function names = normalize_names(names,count)

if ischar(names)
    names = {names};
elseif isstring(names)
    names = cellstr(names(:))';
elseif iscell(names)
    names = reshape(names,1,[]);
else
    error('ISYMREG:InvalidOutputNames','Output names must be supplied as text.');
end

if numel(names) == 1 && count > 1
    base_name = strtrim(char(names{1}));
    if isempty(base_name)
        base_name = 'y';
    end
    names = arrayfun(@(index) [base_name '_' num2str(index)], ...
        1:count,'UniformOutput',false);
elseif numel(names) ~= count
    error('ISYMREG:InvalidOutputNames', ...
        'The number of output names must match the number of outputs.');
end

for output_index = 1:count
    if isstring(names{output_index}) && isscalar(names{output_index})
        names{output_index} = char(names{output_index});
    end
    if ~ischar(names{output_index}) || size(names{output_index},1) ~= 1 || ...
            isempty(strtrim(names{output_index}))
        error('ISYMREG:InvalidOutputNames', ...
            'Every output name must be a nonempty text scalar.');
    end
    names{output_index} = strtrim(names{output_index});
end

end
