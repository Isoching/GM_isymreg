function metrics = isymreg_tree_metrics(expression)

if ischar(expression)
    metrics = measure_expression(expression);
    return
end

if ~iscell(expression) || isempty(expression)
    error('Expression must be a character vector or a nonempty cell array.');
end

metrics.node_count = 0;
metrics.complexity = 0;
metrics.depth = 0;

for index = 1:numel(expression)
    item_metrics = measure_expression(expression{index});
    metrics.node_count = metrics.node_count + item_metrics.node_count;
    metrics.complexity = metrics.complexity + item_metrics.complexity;
    metrics.depth = max(metrics.depth,item_metrics.depth);
end

function metrics = measure_expression(expression)

if ~ischar(expression)
    error('Each expression must be a character vector.');
end

open_parentheses = strfind(expression,'(');
open_constants = strfind(expression,'[');
input_tokens = regexp(expression,'x\d+','start');

metrics.node_count = numel(open_parentheses) + numel(open_constants) + numel(input_tokens);
metrics.depth = expression_depth(expression);

leaf_count = numel(open_constants) + numel(input_tokens);
metrics.complexity = leaf_count;

for index = 1:numel(open_parentheses)
    function_index = open_parentheses(index) - 1;
    [~,subtree] = isymreg_extract_subtree(function_index,expression);
    metrics.complexity = metrics.complexity + subtree_node_count(subtree);
end

function depth = expression_depth(expression)

expression = strrep(expression,'()','');
open_parentheses = strfind(expression,'(');

if isempty(open_parentheses)
    depth = 1;
    return
end

if numel(open_parentheses) == 1
    depth = 2;
    return
end

close_parentheses = strfind(expression,')');
balance = zeros(1,numel(expression));
balance(open_parentheses) = 1;
balance(close_parentheses) = -1;
depth = max(cumsum(balance)) + 1;

function node_count = subtree_node_count(expression)

node_count = numel(strfind(expression,'(')) + ...
    numel(strfind(expression,'[')) + numel(regexp(expression,'x\d+','start'));
