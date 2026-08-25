function value = isymreg_execute_expression_ast(ast,input_data,registry,formal_values,call_stack)

if nargin < 4
    formal_values = {};
end
if nargin < 5
    call_stack = [];
end

switch ast.kind
    case 'input'
        if ast.index > size(input_data,2)
            error('ISYMREG:InputDimensionMismatch', ...
                'Expression references input x%d but only %d columns are available.', ...
                ast.index,size(input_data,2));
        end
        value = input_data(:,ast.index);
    case 'constant'
        value = ast.value;
    case 'formal'
        if ast.index > numel(formal_values)
            error('ISYMREG:InvalidADFConfiguration', ...
                'ADF formal argument %d is not available.',ast.index);
        end
        value = formal_values{ast.index};
    case 'call'
        arguments = cell(1,numel(ast.children));
        for argument_index = 1:numel(ast.children)
            arguments{argument_index} = isymreg_execute_expression_ast( ...
                ast.children{argument_index},input_data,registry,formal_values,call_stack);
        end
        if ast.entry_index > 0
            entry = registry.entries(ast.entry_index);
            if entry.is_adf
                if any(call_stack == ast.entry_index)
                    error('ISYMREG:CyclicADF','Recursive ADF call detected for %s.',entry.name);
                end
                value = isymreg_execute_expression_ast(entry.adf_ast,input_data,registry, ...
                    arguments,[call_stack ast.entry_index]);
            else
                value = feval(entry.handle,arguments{:});
            end
        else
            value = feval(ast.handle,arguments{:});
        end
    otherwise
        error('ISYMREG:InvalidAST','Unknown AST node kind %s.',ast.kind);
end
