function canonical = isymreg_ast_canonical(ast)

switch ast.kind
    case 'input'
        canonical = ['i' sprintf('%d',ast.index) ';'];
    case 'constant'
        value = ast.value;
        if value == 0
            value = 0;
        end
        canonical = ['c' lower(num2hex(double(value))) ';'];
    case 'formal'
        canonical = ['a' sprintf('%d',ast.index) ';'];
    case 'call'
        child_text = cell(1,numel(ast.children));
        for child_index = 1:numel(ast.children)
            child_text{child_index} = isymreg_ast_canonical(ast.children{child_index});
        end
        name = lower(ast.name);
        canonical = ['f' sprintf('%d',numel(name)) ':' name '/' ...
            sprintf('%d',numel(ast.children)) '(' strjoin(child_text,'') ')'];
    otherwise
        error('ISYMREG:InvalidAST','Unknown AST node kind %s.',ast.kind);
end
