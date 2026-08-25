function [signature,canonical_identity] = isymreg_model_signature(encoded_genes,coefficients,isr,registry)

if nargin < 2
    coefficients = [];
end
if nargin < 3
    isr = [];
end
if nargin < 4
    registry = [];
end

genes = normalize_genes(encoded_genes);
if isempty(isr)
    gene_identities = genes;
    identity_version = 'raw_v1';
else
    [~,gene_identities] = isymreg_expression_hash(isr,genes,'auto',registry);
    gene_identities = reshape(gene_identities,1,[]);
    identity_version = 'ast_v1';
end

gene_parts = cell(1,numel(gene_identities));
for gene_index = 1:numel(gene_identities)
    identity = char(gene_identities{gene_index});
    gene_parts{gene_index} = [sprintf('%d:',numel(identity)) identity];
end
coefficient_identity = serialize_coefficients(coefficients);
canonical_identity = [identity_version '|' sprintf('%d|',numel(gene_parts)) ...
    strjoin(gene_parts,'|') '|' coefficient_identity];
signature = ['sha256:' isymreg_hash_bytes(canonical_identity)];

end

function genes = normalize_genes(genes)

if ischar(genes)
    genes = {genes};
elseif isstring(genes)
    genes = cellstr(genes(:))';
elseif iscell(genes)
    genes = reshape(genes,1,[]);
else
    error('ISYMREG:InvalidModelSignature','Model genes must be supplied as text.');
end

for gene_index = 1:numel(genes)
    gene = genes{gene_index};
    if isstring(gene) && isscalar(gene)
        gene = char(gene);
    end
    if ~ischar(gene) || size(gene,1) ~= 1
        error('ISYMREG:InvalidModelSignature', ...
            'Every model gene must be a character vector or string scalar.');
    end
    genes{gene_index} = gene;
end

end

function identity = serialize_coefficients(coefficients)

if iscell(coefficients) && isscalar(coefficients)
    coefficients = coefficients{1};
end
if isempty(coefficients)
    identity = 'empty';
    return
end
if ~isnumeric(coefficients) || ~ismatrix(coefficients) || ~isreal(coefficients) || ...
        any(~isfinite(coefficients(:)))
    error('ISYMREG:InvalidModelSignature', ...
        'Model coefficients must be a finite real numeric matrix.');
end

shape = sprintf('%d,',size(coefficients));
bits = num2hex(double(coefficients(:)));
bit_text = reshape(bits.',1,[]);
identity = [class(coefficients) '|' shape '|' bit_text];

end
