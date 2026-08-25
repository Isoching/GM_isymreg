function registry = isymreg_build_function_registry(isr)

persistent cached_key cached_registry

if ~isstruct(isr) || ~isfield(isr,'nodes') || ~isfield(isr.nodes,'functions') || ...
        ~isfield(isr.nodes.functions,'name')
    error('ISYMREG:InvalidFunctionRegistry','A configured function-node list is required.');
end

configuration = registry_configuration(isr);
raw_key = isymreg_hash_bytes(jsonencode(configuration));
if ~isempty(cached_key) && strcmp(cached_key,raw_key)
    registry = cached_registry;
    return
end

names = configuration.names;
arities = configuration.arities;
active = configuration.active;
pure_flags = configuration.pure;
encoded_ids = repmat({''},1,numel(names));
active_indices = find(active);
if numel(configuration.afid) ~= numel(active_indices)
    error('ISYMREG:InvalidFunctionRegistry', ...
        'The number of encoded function identifiers must match the active function count.');
end
for active_position = 1:numel(active_indices)
    encoded_ids{active_indices(active_position)} = configuration.afid(active_position);
end

template = struct('name','','arity',0,'encoded_id','','handle',[], ...
    'is_adf',false,'adf_index',0,'adf_ast',[],'adf_canonical','', ...
    'pure',false,'source_signature','');
entries = repmat(template,1,numel(names));

for function_index = 1:numel(names)
    name = lower(names{function_index});
    adf_index = find(strcmp(configuration.adf_names,name),1);
    entries(function_index).name = name;
    entries(function_index).arity = arities(function_index);
    entries(function_index).encoded_id = encoded_ids{function_index};
    if isempty(adf_index)
        entries(function_index).handle = str2func(name);
        [source_signature,default_pure] = function_source_signature(name);
        entries(function_index).source_signature = source_signature;
        if isnan(pure_flags(function_index))
            entries(function_index).pure = default_pure;
        else
            entries(function_index).pure = logical(pure_flags(function_index));
        end
    else
        entries(function_index).is_adf = true;
        entries(function_index).adf_index = adf_index;
        entries(function_index).pure = true;
        entries(function_index).source_signature = ['adf:' sprintf('%d',adf_index)];
    end
end

registry.entries = entries;
registry.signature = '';

for adf_index = 1:numel(configuration.adf_names)
    entry_index = find(strcmp({registry.entries.name},configuration.adf_names{adf_index}),1);
    formal_tokens = unique(regexp(configuration.adf_expressions{adf_index}, ...
        '[$#?][0-9]+','match'));
    if isempty(formal_tokens)
        error('ISYMREG:InvalidADFConfiguration','ADF %s must have at least one formal input.', ...
            configuration.adf_names{adf_index});
    end
    registry.entries(entry_index).arity = numel(formal_tokens);
end

for adf_index = 1:numel(configuration.adf_names)
    entry_index = find(strcmp({registry.entries.name},configuration.adf_names{adf_index}),1);
    formal_tokens = unique(regexp(configuration.adf_expressions{adf_index}, ...
        '[$#?][0-9]+','match'));
    ast = isymreg_parse_expression_ast(configuration.adf_expressions{adf_index}, ...
        registry,'decoded',formal_tokens);
    registry.entries(entry_index).adf_ast = ast;
    registry.entries(entry_index).adf_canonical = isymreg_ast_canonical(ast);
end

state = zeros(1,numel(registry.entries));
for entry_index = reshape(find([registry.entries.is_adf]),1,[])
    state = visit_adf(entry_index,state,registry.entries);
end

for iteration = 1:max(1,numel(configuration.adf_names))
    for entry_index = reshape(find([registry.entries.is_adf]),1,[])
        registry.entries(entry_index).pure = ast_is_pure( ...
            registry.entries(entry_index).adf_ast,registry.entries);
    end
end

signature_parts = cell(1,numel(registry.entries));
for entry_index = 1:numel(registry.entries)
    entry = registry.entries(entry_index);
    signature_parts{entry_index} = [entry.name '|' sprintf('%d',entry.arity) '|' ...
        entry.encoded_id '|' sprintf('%d',entry.pure) '|' entry.source_signature '|' ...
        entry.adf_canonical];
end
registry.signature = isymreg_hash_bytes(strjoin(signature_parts,char(30)));
cached_key = raw_key;
cached_registry = registry;

function configuration = registry_configuration(isr)

names = normalize_names(isr.nodes.functions.name);
adf_names = {};
adf_expressions = {};
adf_active = [];
if isfield(isr.nodes,'adf') && isfield(isr.nodes.adf,'name') && ...
        ~isempty(isr.nodes.adf.name)
    adf_names = lower_names(normalize_names(isr.nodes.adf.name));
    if ~isfield(isr.nodes.adf,'expr') || numel(isr.nodes.adf.expr) ~= numel(adf_names)
        error('ISYMREG:InvalidADFConfiguration','Every ADF requires one expression.');
    end
    adf_expressions = normalize_names(isr.nodes.adf.expr);
    if isfield(isr.nodes.adf,'active') && ~isempty(isr.nodes.adf.active)
        adf_active = logical(isr.nodes.adf.active(:)');
    else
        adf_active = true(1,numel(adf_names));
    end
end

if numel(unique(lower_names(names))) ~= numel(names)
    error('ISYMREG:InvalidFunctionRegistry','Registered function names must be unique.');
end

original_count = numel(names);
if isfield(isr.nodes.functions,'active') && ...
        numel(isr.nodes.functions.active) == original_count
    active = logical(isr.nodes.functions.active(:)');
else
    active = true(1,original_count);
end

if isfield(isr.nodes.functions,'arity') && ...
        numel(isr.nodes.functions.arity) == original_count
    arities = double(isr.nodes.functions.arity(:)');
else
    arities = nan(1,original_count);
end

pure = nan(1,original_count);
if isfield(isr.nodes.functions,'pure') && ...
        numel(isr.nodes.functions.pure) == original_count
    pure = double(logical(isr.nodes.functions.pure(:)'));
end

adf_entry_indices = zeros(1,numel(adf_names));
missing_adfs = false(1,numel(adf_names));
adf_arities = zeros(1,numel(adf_names));
for adf_index = 1:numel(adf_names)
    existing = find(strcmpi(names,adf_names{adf_index}),1);
    formal_tokens = unique(regexp(adf_expressions{adf_index},'[$#?][0-9]+','match'));
    adf_arities(adf_index) = numel(formal_tokens);
    if isempty(existing)
        missing_adfs(adf_index) = true;
    else
        adf_entry_indices(adf_index) = existing;
    end
end
missing_indices = find(missing_adfs);
if ~isempty(missing_indices)
    names = [names adf_names(missing_indices)];
    arities = [arities adf_arities(missing_indices)];
    active = [active adf_active(missing_indices)];
    pure = [pure nan(1,numel(missing_indices))];
end
for adf_index = reshape(find(~missing_adfs),1,[])
    arities(adf_entry_indices(adf_index)) = adf_arities(adf_index);
end

for function_index = 1:numel(names)
    if isnan(arities(function_index))
        if any(strcmpi(adf_names,names{function_index}))
            adf_index = find(strcmpi(adf_names,names{function_index}),1);
            formal_tokens = unique(regexp(adf_expressions{adf_index},'[$#?][0-9]+','match'));
            arities(function_index) = numel(formal_tokens);
        else
            try
                arities(function_index) = nargin(names{function_index});
            catch exception
                error('ISYMREG:InvalidFunctionRegistry', ...
                    'Could not determine the arity of function %s: %s',names{function_index},exception.message);
            end
        end
    end
    if arities(function_index) < 0 || mod(arities(function_index),1)
        error('ISYMREG:InvalidFunctionRegistry', ...
            'Function %s must have a fixed nonnegative arity.',names{function_index});
    end
end

if isfield(isr.nodes.functions,'afid') && ~isempty(isr.nodes.functions.afid)
    afid = char(isr.nodes.functions.afid);
else
    afid = default_function_ids(sum(active));
end

configuration = struct('names',{lower_names(names)},'arities',arities,'active',active, ...
    'pure',pure,'afid',afid,'adf_names',{adf_names}, ...
    'adf_expressions',{adf_expressions});

function names = normalize_names(value)

if ischar(value)
    names = {value};
elseif isstring(value)
    names = cellstr(value(:))';
elseif iscell(value)
    names = reshape(value,1,[]);
else
    error('ISYMREG:InvalidFunctionRegistry','Function and ADF names must be text.');
end
for name_index = 1:numel(names)
    if isstring(names{name_index}) && isscalar(names{name_index})
        names{name_index} = char(names{name_index});
    end
    if ~ischar(names{name_index}) || size(names{name_index},1) > 1
        error('ISYMREG:InvalidFunctionRegistry','Function and ADF names must be text scalars.');
    end
    names{name_index} = strtrim(names{name_index});
end

function names = lower_names(names)

names = cellfun(@lower,names,'UniformOutput',false);

function identifiers = default_function_ids(count)

available = setdiff('a':'z','eijx','stable');
if count > numel(available)
    error('ISYMREG:InvalidFunctionRegistry','At most %d active functions are supported.',numel(available));
end
identifiers = available(1:count);

function [signature,pure] = function_source_signature(name)

resolved = which(name);
if isempty(resolved)
    error('ISYMREG:UnknownFunction','Registered function %s cannot be resolved on the MATLAB path.',name);
end
details = dir(resolved);
if isempty(details)
    signature = ['builtin:' resolved];
else
    signature = [resolved '|' sprintf('%.17g',details.datenum) '|' sprintf('%d',details.bytes)];
end
repository_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
node_root = [fullfile(repository_root,'nodefcn') filesep];
pure = startsWith(resolved,'built-in') || startsWith(resolved,node_root);

function state = visit_adf(entry_index,state,entries)

if ~isscalar(entry_index)
    for item = reshape(entry_index,1,[])
        state = visit_adf(item,state,entries);
    end
    return
end
if state(entry_index) == 1
    error('ISYMREG:CyclicADF','ADF definitions contain a recursive dependency involving %s.', ...
        entries(entry_index).name);
elseif state(entry_index) == 2
    return
end
state(entry_index) = 1;
if ~isstruct(entries(entry_index).adf_ast) || ...
        ~isfield(entries(entry_index).adf_ast,'kind')
    error('ISYMREG:InvalidADFConfiguration', ...
        'ADF %s does not have a compiled expression tree.',entries(entry_index).name);
end
dependencies = ast_adf_dependencies(entries(entry_index).adf_ast,entries);
for dependency = reshape(dependencies,1,[])
    state = visit_adf(dependency,state,entries);
end
state(entry_index) = 2;

function dependencies = ast_adf_dependencies(ast,entries)

dependencies = [];
if strcmp(ast.kind,'call')
    if ast.entry_index > 0 && entries(ast.entry_index).is_adf
        dependencies = ast.entry_index;
    end
    child_dependencies = cell(1,numel(ast.children));
    for child_index = 1:numel(ast.children)
        child_dependencies{child_index} = ast_adf_dependencies(ast.children{child_index},entries);
    end
    dependencies = [dependencies child_dependencies{:}];
end
dependencies = unique(dependencies);

function pure = ast_is_pure(ast,entries)

pure = true;
if ~strcmp(ast.kind,'call')
    return
end
if ast.entry_index > 0
    pure = entries(ast.entry_index).pure;
end
for child_index = 1:numel(ast.children)
    pure = pure && ast_is_pure(ast.children{child_index},entries);
end
