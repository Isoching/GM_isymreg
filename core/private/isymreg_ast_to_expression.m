function expression = isymreg_ast_to_expression(ast)

switch ast.kind
    case 'input'
        expression = ['x' sprintf('%d',ast.index)];
    case 'constant'
        value = ast.value;
        if value == 0
            value = 0;
        end
        expression = ['[' sprintf('%.17g',value) ']'];
    case 'formal'
        expression = ['$' sprintf('%d',ast.index)];
    case 'call'
        arguments = cell(1,numel(ast.children));
        for argument_index = 1:numel(ast.children)
            arguments{argument_index} = isymreg_ast_to_expression(ast.children{argument_index});
        end
        expression = [lower(ast.name) '(' strjoin(arguments,',') ')'];
    otherwise
        error('ISYMREG:InvalidAST','Unknown AST node kind %s.',ast.kind);
end
