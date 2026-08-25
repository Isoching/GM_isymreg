function decoded_array = isymreg_tree_to_eval_string(encoded_array,isr)

input_is_char = ischar(encoded_array);
input_is_string = isstring(encoded_array);

if input_is_char
    expression_cells = {encoded_array};
elseif input_is_string
    expression_shape = size(encoded_array);
    expression_cells = cellstr(encoded_array(:));
elseif iscell(encoded_array)
    expression_shape = size(encoded_array);
    expression_cells = encoded_array(:);
else
    error('ISYMREG:InvalidGeneExpressions','Gene expressions must be supplied as text or a cell array of text.');
end

function_count = 0;
if isfield(isr,'nodes') && isfield(isr.nodes,'functions') && ...
        isfield(isr.nodes.functions,'num_active')
    function_count = isr.nodes.functions.num_active;
end

for expression_index = 1:numel(expression_cells)
    expression = expression_cells{expression_index};
    if isstring(expression) && isscalar(expression)
        expression = char(expression);
    end
    if ~ischar(expression) || size(expression,1) > 1
        error('ISYMREG:InvalidGeneExpressions','Each gene expression must be a character vector or string scalar.');
    end
    for function_index = 1:function_count
        function_id = regexptranslate('escape',isr.nodes.functions.afid(function_index));
        token_pattern = ['(?<![A-Za-z0-9_])' function_id '(?=\s*\()'];
        expression = regexprep(expression,token_pattern,isr.nodes.functions.active_name_UC{function_index});
    end
    expression_cells{expression_index} = lower(expression);
end

if input_is_char
    decoded_array = expression_cells{1};
elseif input_is_string
    decoded_array = reshape(string(expression_cells),expression_shape);
else
    decoded_array = reshape(expression_cells,expression_shape);
end
