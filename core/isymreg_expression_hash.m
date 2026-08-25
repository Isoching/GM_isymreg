function [hashes,canonicals,programs] = isymreg_expression_hash(isr,expressions,format,registry)

if nargin < 3 || isempty(format)
    format = 'auto';
end
if nargin < 4 || isempty(registry)
    registry = isymreg_build_function_registry(isr);
end

[expression_cells,input_kind,input_shape] = normalize_expressions(expressions);
hash_cells = cell(size(expression_cells));
canonical_cells = cell(size(expression_cells));
program_cells = cell(size(expression_cells));
for expression_index = 1:numel(expression_cells)
    program_cells{expression_index} = isymreg_compile_expression( ...
        isr,expression_cells{expression_index},format,registry);
    hash_cells{expression_index} = program_cells{expression_index}.hash;
    canonical_cells{expression_index} = program_cells{expression_index}.canonical;
end

switch input_kind
    case 'char'
        hashes = hash_cells{1};
        canonicals = canonical_cells{1};
        programs = program_cells{1};
    case 'string'
        hashes = reshape(string(hash_cells),input_shape);
        canonicals = reshape(string(canonical_cells),input_shape);
        programs = reshape(program_cells,input_shape);
    otherwise
        hashes = reshape(hash_cells,input_shape);
        canonicals = reshape(canonical_cells,input_shape);
        programs = reshape(program_cells,input_shape);
end

function [cells,input_kind,input_shape] = normalize_expressions(expressions)

if ischar(expressions)
    cells = {expressions};
    input_kind = 'char';
    input_shape = [1 1];
elseif isstring(expressions)
    input_shape = size(expressions);
    cells = cellstr(expressions(:));
    input_kind = 'string';
elseif iscell(expressions)
    input_shape = size(expressions);
    cells = expressions(:);
    input_kind = 'cell';
else
    error('ISYMREG:InvalidGeneExpressions','Expressions must be text or a cell array of text.');
end

for expression_index = 1:numel(cells)
    if isstring(cells{expression_index}) && isscalar(cells{expression_index})
        cells{expression_index} = char(cells{expression_index});
    end
    if ~ischar(cells{expression_index}) || size(cells{expression_index},1) > 1
        error('ISYMREG:InvalidGeneExpressions','Each expression must be a text scalar.');
    end
end
