function ast = isymreg_parse_expression_ast(expression,registry,format,formal_tokens)

if nargin < 3 || isempty(format)
    format = 'auto';
end
if nargin < 4
    formal_tokens = {};
end
if isstring(expression) && isscalar(expression)
    expression = char(expression);
end
if ~ischar(expression) || size(expression,1) > 1 || isempty(strtrim(expression))
    error('ISYMREG:InvalidExpression','Expression must be a nonempty character vector or string scalar.');
end

format = lower(char(format));
if ~ismember(format,{'auto','encoded','decoded'})
    error('ISYMREG:InvalidExpressionFormat','Expression format must be auto, encoded, or decoded.');
end

[ast,position] = parse_additive(expression,1,registry,format,formal_tokens);
position = skip_space(expression,position);
if position <= numel(expression)
    error('ISYMREG:InvalidExpression','Unexpected token at character %d.',position);
end

function [node,position] = parse_additive(text,position,registry,format,formal_tokens)

[node,position] = parse_multiplicative(text,position,registry,format,formal_tokens);
while true
    position = skip_space(text,position);
    if position > numel(text) || ~ismember(text(position),'+-')
        return
    end
    operator = text(position);
    position = position + 1;
    [right,position] = parse_multiplicative(text,position,registry,format,formal_tokens);
    if operator == '+'
        node = call_node('plus',2,{node,right},0,str2func('plus'));
    else
        node = call_node('minus',2,{node,right},0,str2func('minus'));
    end
end

function [node,position] = parse_multiplicative(text,position,registry,format,formal_tokens)

[node,position] = parse_unary(text,position,registry,format,formal_tokens);
while true
    position = skip_space(text,position);
    [operator,next_position] = read_multiplicative_operator(text,position);
    if isempty(operator)
        return
    end
    [right,position] = parse_unary(text,next_position,registry,format,formal_tokens);
    switch operator
        case '.*'
            node = call_node('times',2,{node,right},0,str2func('times'));
        case '*'
            node = call_node('mtimes',2,{node,right},0,str2func('mtimes'));
        case './'
            node = call_node('rdivide',2,{node,right},0,str2func('rdivide'));
        case '/'
            node = call_node('mrdivide',2,{node,right},0,str2func('mrdivide'));
    end
end

function [node,position] = parse_unary(text,position,registry,format,formal_tokens)

position = skip_space(text,position);
if position <= numel(text) && text(position) == '+'
    [node,position] = parse_unary(text,position+1,registry,format,formal_tokens);
    return
end
if position <= numel(text) && text(position) == '-'
    [child,position] = parse_unary(text,position+1,registry,format,formal_tokens);
    if strcmp(child.kind,'constant')
        node = constant_node(-child.value);
    else
        node = call_node('uminus',1,{child},0,str2func('uminus'));
    end
    return
end
[node,position] = parse_power(text,position,registry,format,formal_tokens);

function [node,position] = parse_power(text,position,registry,format,formal_tokens)

[node,position] = parse_primary(text,position,registry,format,formal_tokens);
position = skip_space(text,position);
if position > numel(text)
    return
end
if position + 1 <= numel(text) && strcmp(text(position:position+1),'.^')
    operator = '.^';
    position = position + 2;
elseif text(position) == '^'
    operator = '^';
    position = position + 1;
else
    return
end
[right,position] = parse_unary(text,position,registry,format,formal_tokens);
if strcmp(operator,'.^')
    node = call_node('power',2,{node,right},0,str2func('power'));
else
    node = call_node('mpower',2,{node,right},0,str2func('mpower'));
end

function [node,position] = parse_primary(text,position,registry,format,formal_tokens)

position = skip_space(text,position);
if position > numel(text)
    error('ISYMREG:InvalidExpression','Expression ended before an operand was found.');
end

if text(position) == '('
    [node,position] = parse_additive(text,position+1,registry,format,formal_tokens);
    position = skip_space(text,position);
    if position > numel(text) || text(position) ~= ')'
        error('ISYMREG:InvalidExpression','Missing closing parenthesis.');
    end
    position = position + 1;
    return
end

if text(position) == '['
    closing_offset = find(text(position+1:end) == ']',1);
    if isempty(closing_offset)
        error('ISYMREG:InvalidExpression','Missing closing bracket for a constant.');
    end
    closing_position = position + closing_offset;
    token = strtrim(text(position+1:closing_position-1));
    value = parse_numeric_token(token);
    node = constant_node(value);
    position = closing_position + 1;
    return
end

remaining = text(position:end);
formal_match = regexp(remaining,'^[\$#\?][0-9]+','match','once');
if ~isempty(formal_match)
    formal_index = find(strcmp(formal_tokens,formal_match),1);
    if isempty(formal_index)
        error('ISYMREG:InvalidExpression','Unknown ADF formal token %s.',formal_match);
    end
    node = formal_node(formal_index);
    position = position + numel(formal_match);
    return
end

number_match = regexp(remaining,'^(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?','match','once');
if ~isempty(number_match)
    node = constant_node(parse_numeric_token(number_match));
    position = position + numel(number_match);
    return
end

identifier = regexp(remaining,'^[A-Za-z_][A-Za-z0-9_]*','match','once');
if isempty(identifier)
    error('ISYMREG:InvalidExpression','Unexpected token at character %d.',position);
end
position = position + numel(identifier);

input_match = regexp(identifier,'^[xX]([0-9]+)$','tokens','once');
if ~isempty(input_match)
    input_index = str2double(input_match{1});
    if input_index < 1 || mod(input_index,1)
        error('ISYMREG:InvalidExpression','Input indices must be positive integers.');
    end
    if isempty(formal_tokens)
        node = input_node(input_index);
    elseif input_index <= numel(formal_tokens)
        node = formal_node(input_index);
    else
        error('ISYMREG:InvalidExpression', ...
            'ADF input x%d exceeds its formal argument count.',input_index);
    end
    return
end

position = skip_space(text,position);
if position > numel(text) || text(position) ~= '('
    error('ISYMREG:InvalidExpression','Function %s must be followed by parentheses.',identifier);
end
[entry_index,entry] = resolve_function(identifier,registry,format);
position = position + 1;
position = skip_space(text,position);
children = cell(1,entry.arity);
child_count = 0;
if position <= numel(text) && text(position) == ')'
    position = position + 1;
else
    while true
        [child,position] = parse_additive(text,position,registry,format,formal_tokens);
        child_count = child_count + 1;
        if child_count > entry.arity
            error('ISYMREG:InvalidExpressionArity', ...
                'Function %s expects %d arguments but received more.',entry.name,entry.arity);
        end
        children{child_count} = child;
        position = skip_space(text,position);
        if position > numel(text)
            error('ISYMREG:InvalidExpression','Missing closing parenthesis for function %s.',identifier);
        elseif text(position) == ')'
            position = position + 1;
            break
        elseif text(position) == ','
            position = position + 1;
        else
            error('ISYMREG:InvalidExpression','Expected a comma or closing parenthesis at character %d.',position);
        end
    end
end
children = children(1:child_count);
if numel(children) ~= entry.arity
    error('ISYMREG:InvalidExpressionArity', ...
        'Function %s expects %d arguments but received %d.',entry.name,entry.arity,numel(children));
end
node = call_node(entry.name,entry.arity,children,entry_index,entry.handle);

function [operator,next_position] = read_multiplicative_operator(text,position)

operator = '';
next_position = position;
if position > numel(text)
    return
end
if position + 1 <= numel(text) && any(strcmp(text(position:position+1),{'.*','./'}))
    operator = text(position:position+1);
    next_position = position + 2;
elseif ismember(text(position),'*/')
    operator = text(position);
    next_position = position + 1;
end

function [entry_index,entry] = resolve_function(identifier,registry,format)

name = lower(identifier);
entry_index = [];
if ismember(format,{'auto','encoded'}) && numel(name) == 1
    entry_index = find(strcmp({registry.entries.encoded_id},name),1);
end
if isempty(entry_index) && ismember(format,{'auto','decoded'})
    entry_index = find(strcmp({registry.entries.name},name),1);
end
if isempty(entry_index)
    error('ISYMREG:UnknownFunction','Function %s is not registered for this run.',identifier);
end
entry = registry.entries(entry_index);

function value = parse_numeric_token(token)

normalized = regexprep(strtrim(token),'[dD]','e');
if isempty(regexp(normalized,'^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$','once'))
    error('ISYMREG:InvalidExpression','Constants must be finite real scalar numbers.');
end
value = str2double(normalized);
if ~isscalar(value) || ~isreal(value) || ~isfinite(value)
    error('ISYMREG:InvalidExpression','Constants must be finite real scalar numbers.');
end
if value == 0
    value = 0;
end

function position = skip_space(text,position)

while position <= numel(text) && isspace(text(position))
    position = position + 1;
end

function node = input_node(index)

node = struct('kind','input','index',index,'value',[],'name','', ...
    'arity',0,'children',{{}},'entry_index',0,'handle',[]);

function node = constant_node(value)

if value == 0
    value = 0;
end
node = struct('kind','constant','index',0,'value',value,'name','', ...
    'arity',0,'children',{{}},'entry_index',0,'handle',[]);

function node = formal_node(index)

node = struct('kind','formal','index',index,'value',[],'name','', ...
    'arity',0,'children',{{}},'entry_index',0,'handle',[]);

function node = call_node(name,arity,children,entry_index,handle)

node = struct('kind','call','index',0,'value',[],'name',lower(name), ...
    'arity',arity,'children',{children},'entry_index',entry_index,'handle',handle);
