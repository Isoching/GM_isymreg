function [signature,canonical_identity] = isymreg_structural_signature( ...
        isr,encoded_genes,registry)

if nargin < 3 || isempty(registry)
    registry = isymreg_build_function_registry(isr);
end
genes = normalize_genes(encoded_genes);
canonical_genes = cell(size(genes));
for gene_index = 1:numel(genes)
    program = isymreg_compile_expression(isr,genes{gene_index}, ...
        'auto',registry);
    canonical_genes{gene_index} = structural_ast_canonical(program.ast);
end
canonical_genes = sort(reshape(canonical_genes,1,[]));
parts = cell(1,numel(canonical_genes));
for gene_index = 1:numel(canonical_genes)
    identity = canonical_genes{gene_index};
    if isstring(identity) && isscalar(identity)
        identity = char(identity);
    end
    parts{gene_index} = [sprintf('%d:',numel(identity)) identity];
end
canonical_identity = ['ast_structure_v1|' ...
    sprintf('%d|',numel(parts)) strjoin(parts,'|')];
signature = ['sha256:' isymreg_hash_bytes(canonical_identity)];

end

function canonical = structural_ast_canonical(ast)

switch ast.kind
    case 'input'
        canonical = ['i' sprintf('%d',ast.index) ';'];
    case 'constant'
        canonical = 'c;';
    case 'formal'
        canonical = ['a' sprintf('%d',ast.index) ';'];
    case 'call'
        children = cell(1,numel(ast.children));
        for child_index = 1:numel(ast.children)
            children{child_index} = ...
                structural_ast_canonical(ast.children{child_index});
        end
        name = lower(ast.name);
        canonical = ['f' sprintf('%d',numel(name)) ':' name '/' ...
            sprintf('%d',numel(ast.children)) '(' strjoin(children,'') ')'];
    otherwise
        error('ISYMREG:InvalidStructuralSignature', ...
            'Unknown AST node kind %s.',ast.kind);
end

end

function genes = normalize_genes(genes)

if ischar(genes)
    genes = {genes};
elseif isstring(genes)
    genes = cellstr(genes(:))';
elseif iscell(genes)
    genes = reshape(genes,1,[]);
else
    error('ISYMREG:InvalidStructuralSignature', ...
        'Model genes must be supplied as text.');
end
if isempty(genes)
    error('ISYMREG:InvalidStructuralSignature', ...
        'A structural signature requires at least one gene.');
end
for gene_index = 1:numel(genes)
    gene = genes{gene_index};
    if isstring(gene) && isscalar(gene)
        gene = char(gene);
    end
    if ~ischar(gene) || size(gene,1) ~= 1
        error('ISYMREG:InvalidStructuralSignature', ...
            'Every model gene must be a text scalar.');
    end
    genes{gene_index} = gene;
end

end
