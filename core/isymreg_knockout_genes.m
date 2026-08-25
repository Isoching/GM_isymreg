function treestrs = isymreg_knockout_genes(treestrs, knockout)

if numel(knockout) ~= numel(treestrs)
    error('Knockout must be a vector the same length as the number of genes in the supplied individual');
end

knockout = logical(knockout);

treestrs(knockout) = [];

if isempty(treestrs)
    error('Cannot perform knockout. There are no genes left in the selected individual.');
end
