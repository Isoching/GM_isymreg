function [design_matrix,gene_outputs,evaluation_strings,metadata] = isymreg_evaluate_genes(isr,gene_expressions,input_data,context)

if nargin < 4 || isempty(context)
    context = struct;
end
if ~isstruct(context) || ~isscalar(context)
    error('ISYMREG:InvalidEvaluationContext','Evaluation context must be a scalar structure.');
end

validateattributes(input_data,{'numeric'},{'2d','real','finite'});
[gene_cells,evaluation_strings] = normalize_gene_expressions(gene_expressions,isr);
format = context_value(context,'expression_format','auto');
use_cache = resolve_cache_enabled(isr,context);
max_cache_bytes = resolve_cache_bytes(isr,context);
max_ast_entries = resolve_ast_entries(isr);

if logical_context_value(context,'reset_cache',false)
    isymreg_evaluation_cache('reset','',[],max_cache_bytes);
    isymreg_ast_cache('reset','',[],max_ast_entries);
end

registry = isymreg_build_function_registry(isr);
sample_count = size(input_data,1);
gene_count = numel(gene_cells);
gene_outputs = zeros(sample_count,gene_count);
programs = cell(1,gene_count);
gene_hashes = cell(1,gene_count);
canonicals = cell(1,gene_count);
cacheable = false(1,gene_count);
cache_hits = false(1,gene_count);

if use_cache
    dataset_hash = resolve_dataset_hash(input_data,context,isr);
else
    dataset_hash = '';
end
cache_namespace = context_value(context,'cache_namespace','default');

for gene_index = 1:gene_count
    try
        programs{gene_index} = isymreg_compile_expression( ...
            isr,gene_cells{gene_index},format,registry);
    catch exception
        if startsWith(exception.identifier,'ISYMREG:')
            error('ISYMREG:GeneEvaluationFailed', ...
                'Gene %d could not be compiled: %s',gene_index,exception.message);
        end
        rethrow(exception);
    end

    program = programs{gene_index};
    gene_hashes{gene_index} = program.hash;
    canonicals{gene_index} = program.canonical;
    cacheable(gene_index) = program.cacheable;

    if any(program.input_indices > size(input_data,2))
        error('ISYMREG:InputDimensionMismatch', ...
            'Gene %d references an input column that is not present in the supplied data.',gene_index);
    end

    cache_key = ['isymreg_ast_v1' char(30) cache_namespace char(30) registry.signature char(30) ...
        dataset_hash char(30) program.hash char(30) program.canonical];
    found = false;
    if use_cache && program.cacheable
        [gene_value,found] = isymreg_evaluation_cache( ...
            'get',cache_key,[],max_cache_bytes);
    end

    if ~found
        try
            gene_value = isymreg_execute_expression_ast( ...
                program.ast,input_data,registry);
        catch exception
            if strcmp(exception.identifier,'ISYMREG:InputDimensionMismatch')
                rethrow(exception);
            end
            error('ISYMREG:GeneEvaluationFailed', ...
                'Gene %d could not be evaluated: %s',gene_index,exception.message);
        end
        gene_value = normalize_gene_output(gene_value,sample_count,gene_index);
        if use_cache && program.cacheable
            isymreg_evaluation_cache('put',cache_key,gene_value,max_cache_bytes);
        end
    end
    cache_hits(gene_index) = found;
    gene_outputs(:,gene_index) = gene_value;
end

design_matrix = [ones(sample_count,1) gene_outputs];
[~,~,global_cache_stats] = isymreg_evaluation_cache('stats','',[],max_cache_bytes);
metadata = struct;
metadata.gene_hashes = gene_hashes;
metadata.canonicals = canonicals;
metadata.input_indices = cellfun(@(program) program.input_indices,programs,'UniformOutput',false);
metadata.cacheable = cacheable;
cache_misses = 0;
if use_cache
    cache_misses = sum(~cache_hits);
end
metadata.cache = struct('enabled',use_cache,'dataset_hash',dataset_hash, ...
    'hits',sum(cache_hits),'misses',cache_misses,'hit_mask',cache_hits, ...
    'max_bytes',max_cache_bytes,'global',global_cache_stats);
metadata.registry_signature = registry.signature;

function [gene_cells,evaluation_strings] = normalize_gene_expressions(gene_expressions,isr)

evaluation_strings = isymreg_tree_to_eval_string(gene_expressions,isr);
if ischar(gene_expressions)
    gene_cells = {gene_expressions};
elseif isstring(gene_expressions)
    gene_cells = cellstr(gene_expressions(:))';
elseif iscell(gene_expressions)
    gene_cells = reshape(gene_expressions,1,[]);
else
    error('ISYMREG:InvalidGeneExpressions', ...
        'Gene expressions must be supplied as text or a cell array of text.');
end

for gene_index = 1:numel(gene_cells)
    if isstring(gene_cells{gene_index}) && isscalar(gene_cells{gene_index})
        gene_cells{gene_index} = char(gene_cells{gene_index});
    end
    if ~ischar(gene_cells{gene_index}) || size(gene_cells{gene_index},1) > 1
        error('ISYMREG:InvalidGeneExpressions', ...
            'Each gene expression must be a character vector or string scalar.');
    end
end

if ischar(evaluation_strings)
    evaluation_strings = {evaluation_strings};
elseif isstring(evaluation_strings)
    evaluation_strings = cellstr(evaluation_strings(:))';
else
    evaluation_strings = reshape(evaluation_strings,1,[]);
end

function gene_value = normalize_gene_output(gene_value,sample_count,gene_index)

if isscalar(gene_value) && sample_count ~= 1
    gene_value = repmat(gene_value,sample_count,1);
end
if ~isnumeric(gene_value) || size(gene_value,1) ~= sample_count || size(gene_value,2) ~= 1
    error('ISYMREG:InvalidGeneOutput', ...
        'Gene %d must produce one numeric value per input row.',gene_index);
end
if ~isreal(gene_value) || any(~isfinite(gene_value(:)))
    error('ISYMREG:InvalidGeneOutput', ...
        'Gene %d produced non-finite or complex values.',gene_index);
end

function enabled = resolve_cache_enabled(isr,context)

if isfield(context,'use_cache') && ~isempty(context.use_cache)
    enabled = logical_scalar(context.use_cache,'use_cache');
    return
end
enabled = false;
if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'usecache') && ...
        ~logical_scalar(isr.runcontrol.usecache,'runcontrol.usecache')
    return
end
if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'cache') && ...
        isstruct(isr.runcontrol.cache)
    if isfield(isr.runcontrol.cache,'gene_outputs')
        enabled = logical_scalar(isr.runcontrol.cache.gene_outputs,'runcontrol.cache.gene_outputs');
        return
    elseif isfield(isr.runcontrol.cache,'use_gene_outputs')
        enabled = logical_scalar(isr.runcontrol.cache.use_gene_outputs,'runcontrol.cache.use_gene_outputs');
        return
    end
end
if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'usecache')
    enabled = logical_scalar(isr.runcontrol.usecache,'runcontrol.usecache');
end

function max_bytes = resolve_cache_bytes(isr,context)

max_bytes = 256 * 1024 * 1024;
if isfield(context,'cache_max_bytes') && ~isempty(context.cache_max_bytes)
    max_bytes = context.cache_max_bytes;
elseif isfield(isr,'runcontrol') && isfield(isr.runcontrol,'cache') && ...
        isstruct(isr.runcontrol.cache) && isfield(isr.runcontrol.cache,'max_gene_bytes')
    max_bytes = isr.runcontrol.cache.max_gene_bytes;
end
if ~isnumeric(max_bytes) || ~isscalar(max_bytes) || ~isreal(max_bytes) || ...
        ~isfinite(max_bytes) || max_bytes < 0
    error('ISYMREG:InvalidEvaluationContext','Gene cache capacity must be a finite nonnegative scalar.');
end
max_bytes = floor(double(max_bytes));

function max_entries = resolve_ast_entries(isr)

max_entries = 10000;
if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'cache') && ...
        isstruct(isr.runcontrol.cache) && isfield(isr.runcontrol.cache,'max_ast_entries')
    max_entries = isr.runcontrol.cache.max_ast_entries;
end
if ~isnumeric(max_entries) || ~isscalar(max_entries) || ~isreal(max_entries) || ...
        ~isfinite(max_entries) || max_entries < 1
    error('ISYMREG:InvalidEvaluationContext','AST cache capacity must be a positive finite scalar.');
end
max_entries = floor(double(max_entries));

function hash = resolve_dataset_hash(input_data,context,isr)

if isfield(context,'dataset_hash') && ~isempty(context.dataset_hash)
    hash = context.dataset_hash;
    if isstring(hash) && isscalar(hash)
        hash = char(hash);
    end
    if ~ischar(hash) || size(hash,1) > 1
        error('ISYMREG:InvalidEvaluationContext','dataset_hash must be a text scalar.');
    end
    return
end
if isfield(context,'partition') && ~isempty(context.partition)
    partition = context.partition;
    if isstring(partition) && isscalar(partition)
        partition = char(partition);
    end
    if ~ischar(partition) || size(partition,1) > 1
        error('ISYMREG:InvalidEvaluationContext','partition must be a text scalar.');
    end
    partition = lower(strtrim(partition));
    current_hash = isymreg_hash_numeric_data(input_data);
    if isfield(isr,'runcontrol') && isfield(isr.runcontrol,'cache') && ...
            isstruct(isr.runcontrol.cache) && ...
            isfield(isr.runcontrol.cache,'dataset_hashes') && ...
            isstruct(isr.runcontrol.cache.dataset_hashes) && ...
            isfield(isr.runcontrol.cache.dataset_hashes,partition)
        stored_hash = isr.runcontrol.cache.dataset_hashes.(partition);
        if isstring(stored_hash) && isscalar(stored_hash)
            stored_hash = char(stored_hash);
        end
        if ~ischar(stored_hash) || size(stored_hash,1) > 1
            error('ISYMREG:InvalidEvaluationContext', ...
                'Cached partition hashes must be text scalars.');
        end
        if strcmp(stored_hash,current_hash)
            hash = stored_hash;
        else
            hash = current_hash;
        end
        return
    end
    hash = current_hash;
    return
end
hash = isymreg_hash_numeric_data(input_data);

function value = context_value(context,name,default_value)

if isfield(context,name) && ~isempty(context.(name))
    value = context.(name);
else
    value = default_value;
end
if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) > 1
    error('ISYMREG:InvalidEvaluationContext','%s must be a text scalar.',name);
end

function value = logical_context_value(context,name,default_value)

if isfield(context,name) && ~isempty(context.(name))
    value = logical_scalar(context.(name),name);
else
    value = default_value;
end

function value = logical_scalar(input,name)

if ~(islogical(input) || isnumeric(input)) || ~isscalar(input) || ...
        ~isreal(input) || ~isfinite(double(input))
    error('ISYMREG:InvalidEvaluationContext','%s must be a logical scalar.',name);
end
value = logical(input);
