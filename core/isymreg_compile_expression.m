function [program,registry] = isymreg_compile_expression(isr,expression,format,registry)

if nargin < 3 || isempty(format)
    format = 'auto';
end
if nargin < 4 || isempty(registry)
    registry = isymreg_build_function_registry(isr);
end
if isstring(expression) && isscalar(expression)
    expression = char(expression);
end
if ~ischar(expression) || size(expression,1) > 1
    error('ISYMREG:InvalidExpression','Expression must be a character vector or string scalar.');
end
format = lower(char(format));

cache_key = [registry.signature char(29) format char(29) expression];
[program,found] = isymreg_ast_cache('get',cache_key,[],resolve_ast_cache_limit(isr));
if found
    return
end

ast = isymreg_parse_expression_ast(expression,registry,format,{});
canonical = isymreg_ast_canonical(ast);
program = struct;
program.source = expression;
program.format = format;
program.ast = ast;
program.canonical = canonical;
program.hash = isymreg_hash_bytes([registry.signature char(30) canonical]);
program.decoded = isymreg_ast_to_expression(ast);
program.input_indices = unique(collect_input_indices(ast));
program.node_count = count_nodes(ast);
program.depth = tree_depth(ast);
program.registry_signature = registry.signature;
program.cacheable = ast_is_cacheable(ast,registry.entries);
isymreg_ast_cache('put',cache_key,program,resolve_ast_cache_limit(isr));

function limit = resolve_ast_cache_limit(isr)

limit = 10000;
if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'cache') && ...
        isstruct(isr.runcontrol.cache) && isfield(isr.runcontrol.cache,'max_ast_entries')
    candidate = isr.runcontrol.cache.max_ast_entries;
    if isnumeric(candidate) && isscalar(candidate) && isfinite(candidate) && candidate >= 1
        limit = floor(double(candidate));
    end
end

function indices = collect_input_indices(ast)

indices = [];
if strcmp(ast.kind,'input')
    indices = ast.index;
elseif strcmp(ast.kind,'call')
    child_indices = cell(1,numel(ast.children));
    for child_index = 1:numel(ast.children)
        child_indices{child_index} = collect_input_indices(ast.children{child_index});
    end
    indices = [child_indices{:}];
end

function count = count_nodes(ast)

count = 1;
if strcmp(ast.kind,'call')
    for child_index = 1:numel(ast.children)
        count = count + count_nodes(ast.children{child_index});
    end
end

function depth = tree_depth(ast)

depth = 1;
if strcmp(ast.kind,'call') && ~isempty(ast.children)
    child_depths = zeros(1,numel(ast.children));
    for child_index = 1:numel(ast.children)
        child_depths(child_index) = tree_depth(ast.children{child_index});
    end
    depth = 1 + max(child_depths);
end

function cacheable = ast_is_cacheable(ast,entries)

cacheable = true;
if ~strcmp(ast.kind,'call')
    return
end
if ast.entry_index > 0
    cacheable = entries(ast.entry_index).pure;
end
for child_index = 1:numel(ast.children)
    cacheable = cacheable && ast_is_cacheable(ast.children{child_index},entries);
end
