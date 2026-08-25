function input_counts = isymreg_scan_gene_inputs(genes,input_count)

if ~iscell(genes)
    genes = {genes};
end

input_counts = zeros(1,input_count);

for gene_index = 1:numel(genes)
    tokens = regexp(genes{gene_index},'x(\d+)','tokens');
    if isempty(tokens)
        continue
    end
    indices = cellfun(@(token) str2double(token{1}),tokens);
    indices = indices(indices >= 1 & indices <= input_count);
    if ~isempty(indices)
        input_counts = input_counts + accumarray(indices(:),1,[input_count 1])';
    end
end
