function isr = isymreg_validate_config(isr)
isr.info.log0state = warning('query','MATLAB:log:logOfZero');
warning('off','MATLAB:log:logOfZero')

if ischar(isr.fitness.fitfun) || ...
        (isstring(isr.fitness.fitfun) && isscalar(isr.fitness.fitfun))
    isr.fitness.fitfun = str2func(char(isr.fitness.fitfun));
end

isr.runcontrol.pop_size = ceil(isr.runcontrol.pop_size);
if isr.runcontrol.pop_size < 2
    error('Population size must be at least 2. Set isr.runcontrol.pop_size >= 2')
end

isr.runcontrol.num_gen = ceil(isr.runcontrol.num_gen);
if isr.runcontrol.num_gen < 1
    error('ISYMREG must run for at least one generation. Set isr.runcontrol.num_gen >= 1');
end

isr.runcontrol.runs = ceil(isr.runcontrol.runs);
if isr.runcontrol.runs < 1
    error('ISYMREG must have at least 1 independent run. Set isr.runcontrol.runs >= 1');
end

isr.runcontrol.verbose = ceil(isr.runcontrol.verbose);
if isr.runcontrol.verbose < 0
    error('The verbose parameter cannot be negative. Set isr.runcontrol.verbose >= 0');
end

if ~isfield(isr.runcontrol,'cache') || ~isstruct(isr.runcontrol.cache) || ...
        ~isscalar(isr.runcontrol.cache)
    error('ISYMREG:InvalidCacheConfig','isr.runcontrol.cache must be a scalar structure.');
end
cache_fields = {'gene_outputs','reset_each_run'};
for cache_field_index = 1:numel(cache_fields)
    cache_field = cache_fields{cache_field_index};
    if ~isfield(isr.runcontrol.cache,cache_field) || ...
            ~is_logical_scalar(isr.runcontrol.cache.(cache_field))
        error('ISYMREG:InvalidCacheConfig', ...
            'isr.runcontrol.cache.%s must be a logical scalar.',cache_field);
    end
    isr.runcontrol.cache.(cache_field) = logical(isr.runcontrol.cache.(cache_field));
end
if ~isfield(isr.runcontrol.cache,'max_gene_bytes') || ...
        ~isnumeric(isr.runcontrol.cache.max_gene_bytes) || ...
        ~isscalar(isr.runcontrol.cache.max_gene_bytes) || ...
        ~isreal(isr.runcontrol.cache.max_gene_bytes) || ...
        ~isfinite(isr.runcontrol.cache.max_gene_bytes) || ...
        isr.runcontrol.cache.max_gene_bytes < 0
    error('ISYMREG:InvalidCacheConfig', ...
        'isr.runcontrol.cache.max_gene_bytes must be a finite nonnegative scalar.');
end
if ~isfield(isr.runcontrol.cache,'max_ast_entries') || ...
        ~isnumeric(isr.runcontrol.cache.max_ast_entries) || ...
        ~isscalar(isr.runcontrol.cache.max_ast_entries) || ...
        ~isreal(isr.runcontrol.cache.max_ast_entries) || ...
        ~isfinite(isr.runcontrol.cache.max_ast_entries) || ...
        isr.runcontrol.cache.max_ast_entries < 1 || ...
        mod(isr.runcontrol.cache.max_ast_entries,1) ~= 0
    error('ISYMREG:InvalidCacheConfig', ...
        'isr.runcontrol.cache.max_ast_entries must be a positive integer.');
end
isr.runcontrol.cache.max_gene_bytes = floor(double(isr.runcontrol.cache.max_gene_bytes));
isr.runcontrol.cache.max_ast_entries = double(isr.runcontrol.cache.max_ast_entries);

isr.treedef.max_depth = ceil(isr.treedef.max_depth);
if isr.treedef.max_depth < 1
    error('isr.treedef.max_depth must be >= 1');
end

isr.treedef.max_mutate_depth = ceil(isr.treedef.max_mutate_depth);
if isr.treedef.max_mutate_depth < 1
    error('isr.treedef.max_mutate_depth must be >= 1');
end

if isr.treedef.max_mutate_depth > isr.treedef.max_depth
    isr.treedef.max_mutate_depth = isr.treedef.max_depth;
end

if isymreg_is_regression_fitness(isr) || strncmpi(func2str(isr.fitness.fitfun),'binaryclass',11)

    if ~isfield(isr.userdata,'xtrain') || ~isfield(isr.userdata,'ytrain') ...
            || isempty(isr.userdata.xtrain) || isempty(isr.userdata.ytrain)
        error('The fields isr.userdata.xtrain and isr.userdata.ytrain must be populated with data.');
    end

    if isvector(isr.userdata.ytrain) && ...
            size(isr.userdata.ytrain,1) ~= size(isr.userdata.xtrain,1) && ...
            numel(isr.userdata.ytrain) == size(isr.userdata.xtrain,1)
        isr.userdata.ytrain = isr.userdata.ytrain(:);
    end

    if size(isr.userdata.xtrain,1) ~= size(isr.userdata.ytrain,1)
        error('There must be the same number of rows in isr.userdata.xtrain and isr.userdata.ytrain');
    end

    if any(any(~isfinite(isr.userdata.xtrain))) || any(any(~isfinite(isr.userdata.ytrain)))
        error('Non-finite values detected in isr.userdata.xtrain or isr.userdata.ytrain');
    end

    if any(any(~isreal(isr.userdata.xtrain))) || any(any(~isreal(isr.userdata.ytrain)))
        error('Complex values detected in isr.userdata.xtrain or isr.userdata.ytrain');
    end

    [isr.userdata.numytrain,isr.nodes.inputs.num_inp] = ...
        size(isr.userdata.xtrain);
    isr.userdata.num_outputs = size(isr.userdata.ytrain,2);
    isr.userdata = validate_dataset(isr.userdata,'val', ...
        isr.nodes.inputs.num_inp,isr.userdata.num_outputs);
    isr.userdata = validate_dataset(isr.userdata,'test', ...
        isr.nodes.inputs.num_inp,isr.userdata.num_outputs);
    validate_split_isolation(isr.userdata);

end

isr.treedef.max_nodes = ceil(isr.treedef.max_nodes);
if isr.treedef.max_nodes < 1
    error('isr.treedef.max_nodes must be >= 1');
end

isr.treedef.build_method = ceil(isr.treedef.build_method);
if isr.treedef.build_method < 1 || isr.treedef.build_method > 3
    error('isr.treedef.build_method must be set as one of the following: 1 = full 2 = grow 3 = ramped half and half.');
end

if isr.selection.elite_fraction < 0 || isr.selection.elite_fraction > 1
    error('isr.selection.elite_fraction must be >= 0 and <= 1');
end

if ~isfield(isr.selection,'hall_of_fame') || ...
        ~isfield(isr.selection.hall_of_fame,'enabled') || ...
        ~isscalar(isr.selection.hall_of_fame.enabled) || ...
        ~(islogical(isr.selection.hall_of_fame.enabled) || ...
        (isnumeric(isr.selection.hall_of_fame.enabled) && ...
        isreal(isr.selection.hall_of_fame.enabled) && ...
        isfinite(isr.selection.hall_of_fame.enabled) && ...
        ismember(isr.selection.hall_of_fame.enabled,[0 1])))
    error('ISYMREG:InvalidHallOfFameConfig','isr.selection.hall_of_fame.enabled must be a scalar logical value.');
end
isr.selection.hall_of_fame.enabled = logical(isr.selection.hall_of_fame.enabled);
if ~isfield(isr.selection.hall_of_fame,'max_entries') || ...
        ~isscalar(isr.selection.hall_of_fame.max_entries) || ...
        ~isreal(isr.selection.hall_of_fame.max_entries) || ...
        isnan(isr.selection.hall_of_fame.max_entries) || ...
        isr.selection.hall_of_fame.max_entries < 1 || ...
        (isfinite(isr.selection.hall_of_fame.max_entries) && ...
        mod(isr.selection.hall_of_fame.max_entries,1) ~= 0)
    error('ISYMREG:InvalidHallOfFameConfig','isr.selection.hall_of_fame.max_entries must be a positive integer or Inf.');
end
isr.selection.environmental = ...
    validate_environmental_selection(isr.selection.environmental);

if sum([isr.operators.mutation.p_mutate isr.operators.crossover.p_cross isr.operators.directrepro.p_direct]) ~= 1
    error('isr crossover, mutation and direct reproduction probabilities must add up to 1');
end

if size(isr.operators.mutation.mutate_par,2) ~= 6 || ~isrow(isr.operators.mutation.mutate_par)
    error('isr.operators.mutation.mutate_par must be a row vector of length 6');
end

if sum(isr.operators.mutation.mutate_par) ~= 1
    error('The probabilities in isr.operators.mutation.mutate_par must add up to 1');
end

if isr.fitness.minimisation
    isr.fitness.minimisation = true;
end

if isr.fitness.complexityMeasure ~= 0 && isr.fitness.complexityMeasure ~= 1
    error('isr.fitness.complexityMeasure must be either 0 or 1');
end

if isr.nodes.const.p_ERC < 0 || isr.nodes.const.p_ERC > 1
    error('isr.nodes.const.p_ERC must be >= 0 and <= 1');
end

if isr.nodes.const.p_int < 0 || isr.nodes.const.p_int > 1
    error('isr.nodes.const.p_int must be >= 0 and <= 1');
end

isr.runcontrol.savefreq = ceil(isr.runcontrol.savefreq);
if isr.runcontrol.savefreq < 0
    error('isr.runcontrol.savefreq must be >= 0');
end

isr.nodes.inputs.num_inp = ceil(isr.nodes.inputs.num_inp);
if isr.nodes.inputs.num_inp < 0
    error('isr.nodes.inputs.num_inp must be >= 0');
end

isr.nodes.const.num_dec_places = ceil(isr.nodes.const.num_dec_places);

if isr.nodes.const.num_dec_places <= 0
    error('isr.nodes.const.num_dec_places must be > 0');
end

if any(size(isr.nodes.const.range) ~= [1 2])
    error('isr.nodes.const.range must be a 2 element row vector');
end

if isr.nodes.const.range(1) > isr.nodes.const.range(2)
    error('Invalid ERC range set in isr.nodes.const.range');
end

isr.nodes.const.rangesize = isr.nodes.const.range(2) - isr.nodes.const.range(1);

if  isr.nodes.inputs.num_inp == 0 && isr.nodes.const.p_ERC > 0
    isr.nodes.const.p_ERC = 1;
end

if ~isfield(isr.nodes.functions,'name') || isempty(isr.nodes.functions.name) || ~iscell(isr.nodes.functions.name)
    error('Filenames for function nodes must be defined as a cell array in isr.nodes.functions.name ');
end

if isfield(isr.nodes.functions,'pure') && ~isempty(isr.nodes.functions.pure)
    pure = isr.nodes.functions.pure;
    if ~(islogical(pure) || isnumeric(pure)) || ~isvector(pure) || ...
            numel(pure) ~= numel(isr.nodes.functions.name) || ...
            any(~isfinite(double(pure(:)))) || ...
            any(~ismember(double(pure(:)),[0 1]))
        error('ISYMREG:InvalidFunctionPurity', ...
            'isr.nodes.functions.pure must contain one logical value per function node.');
    end
    isr.nodes.functions.pure = logical(reshape(pure,1,[]));
end

for i = 1:length(isr.nodes.functions.name)

    file_status = exist(isr.nodes.functions.name{i},'file');
    builtin_status = exist(isr.nodes.functions.name{i},'builtin');
    if file_status == 0 && builtin_status == 0
        error(['The function node "' isr.nodes.functions.name{i} ...
            '" cannot be found on the current path. Check your config file.']);
    end

end

for i = 1:length(isr.evolution.rules.sets)
    the_rule = isr.evolution.rules.sets{i};
    status = exist(func2str(the_rule{1}),'file');
    if status == 0
        error(['The evolutionary rule "' func2str(the_rule{1}) ...
            '" cannot be found on the current path. Check your config file.']);
    end

end

checkfile = exist(func2str(isr.fitness.fitfun),'file');
if ~(checkfile == 2 ) &&  ~(checkfile == 3) && ~(checkfile == 5) && ~(checkfile == 6)
    error('Cannot find a fitness function. In the config file this must be specified as a function handle in the field isr.fitness.fitfun');
end

isr.nodes.const.format = [ '%0.' sprintf('%d',isr.nodes.const.num_dec_places) 'f' ];

if isr.genes.max_genes < 1
    error('isr.genes.max_genes must be > 0');
end

if isr.runcontrol.timeout <= 0
    error('The parameter isr.runcontrol.timeout must be >= 0');
end

if isr.selection.tournament.p_pareto < 0 || isr.selection.tournament.p_pareto > 1
    error('The parameter isr.selection.tournament.p_pareto must be >= 0 and <= 1');
end

isr.evolution.refinement = validate_refinement(isr.evolution.refinement);
isr.evolution.complexity_control = ...
    validate_complexity_control(isr.evolution.complexity_control);
if isr.evolution.complexity_control.enable && ...
        ~isr.selection.environmental.enable
    error('ISYMREG:InvalidComplexityControl', ...
        'Adaptive complexity control requires environmental selection.');
end
isr.evolution.islands = validate_island_config( ...
    isr.evolution.islands,isr.runcontrol.pop_size);
isr.evolution.annealing = validate_annealing_config(isr.evolution.annealing);
isr.evolution.operator_adaptation = validate_operator_adaptation_config( ...
    isr.evolution.operator_adaptation);
isr.evolution.diversity_recovery = validate_diversity_recovery_config( ...
    isr.evolution.diversity_recovery,isr.runcontrol.pop_size);
if isr.evolution.diversity_recovery.enable && ...
        ~isr.selection.environmental.enable
    error('ISYMREG:InvalidDiversityRecoveryConfig', ...
        'Diversity recovery requires environmental selection.');
end
if (isr.evolution.islands.enable || ...
        isr.evolution.operator_adaptation.enable) && ...
        ~isr.selection.environmental.enable
    error('ISYMREG:InvalidEvolutionStrategyConfig', ...
        'Island evolution and operator adaptation require environmental selection.');
end
if isr.evolution.annealing.enable && ~isymreg_is_regression_fitness(isr)
    error('ISYMREG:InvalidAnnealingConfig', ...
        'Simulated annealing currently requires regression fitness.');
end

if ~isfield(isr.fitness,'regression') || ~isfield(isr.fitness.regression,'lambda') || ...
        ~isscalar(isr.fitness.regression.lambda) || ~isfinite(isr.fitness.regression.lambda) || ...
        isr.fitness.regression.lambda < 0
    error('isr.fitness.regression.lambda must be a finite nonnegative scalar.');
end

if isymreg_is_regression_fitness(isr)
    output_options = isymreg_regression_output_options( ...
        isr,isr.userdata.num_outputs);
    isr.fitness.regression.output_weights = output_options.output_weights;
    isr.fitness.regression.output_scale = output_options.output_scale;
    isr.fitness.regression.output_names = output_options.output_names;
    isr.nodes.output.names = output_options.output_names;
    isr.nodes.output.name = output_options.output_name;
else
    output_options.output_count = 1;
end

if ~isfield(isr.fitness,'constraints') || ...
        ~isfield(isr.fitness.constraints,'output_bounds') || ...
        ~valid_output_bounds(isr.fitness.constraints.output_bounds, ...
        output_options.output_count)
    error('ISYMREG:InvalidOutputBounds', ...
        'Output bounds must be a shared two-element vector or one ordered row per output.');
end

if ~isfield(isr.fitness.constraints,'penalty_weight') || ...
        ~isscalar(isr.fitness.constraints.penalty_weight) || ...
        ~isfinite(isr.fitness.constraints.penalty_weight) || ...
        isr.fitness.constraints.penalty_weight < 0
    error('isr.fitness.constraints.penalty_weight must be a finite nonnegative scalar.');
end
isr.fitness.physical = validate_physical_config( ...
    isr.fitness.physical,isr.nodes.inputs.num_inp, ...
    output_options.output_count,configuration_training_count(isr));
isr.active_learning = validate_active_learning_config( ...
    isr.active_learning,isr.nodes.inputs.num_inp,output_options.output_count, ...
    isymreg_is_regression_fitness(isr));

if numel(isr.nodes.inputs.names) > isr.nodes.inputs.num_inp
    error('The supplied input variables ''name'' vector in isr.nodes.inputs.names contains more entries than input variables.');
end

if (~isempty(isr.nodes.adf.name) && ~isa(isr.nodes.adf.name, 'cell')) || (~isempty(isr.nodes.adf.name) && (length(isr.nodes.adf.name) ~= length(isr.nodes.adf.expr)))
    error('The parameter isr.nodes.adf.name must be a cell array of strings with as many as entries as ADF expressions.');
end

if isr.nodes.adf.p_gen < 0 || isr.nodes.adf.p_gen > 1
    error('isr.nodes.adf.p_gen must be >= 0 and <= 1');
end

if isr.nodes.pconst.p_PRC < 0 || isr.nodes.pconst.p_PRC > 1
    error('isr.nodes.pconst.p_PRC must be >= 0 and <= 1');
end

nameInds = find(~cellfun('isempty', isr.nodes.inputs.names));
numDefined = numel(nameInds);
numUnique = numel(unique(isr.nodes.inputs.names(nameInds)));

if numDefined ~= numUnique
    error('Entries of isr.nodes.inputs.names must be unique.');
end

isr.nodes.inputs.namesPlain = isr.nodes.inputs.names;
isr.nodes.output.namePlain = isr.nodes.output.name;
isr.nodes.output.namesPlain = isr.nodes.output.names;
isr.nodes.inputs.namesPlain(nameInds) = regexprep(isr.nodes.inputs.namesPlain(nameInds),'<.*?>','');
isr.nodes.inputs.namesPlain(nameInds) =  regexprep(isr.nodes.inputs.namesPlain(nameInds),'\s+','');
isr.nodes.output.namePlain =  regexprep(isr.nodes.output.namePlain,'<.*?>','');
isr.nodes.output.namePlain =  regexprep(isr.nodes.output.namePlain,'\s+','');
isr.nodes.output.namesPlain = regexprep(isr.nodes.output.namesPlain,'<.*?>','');
isr.nodes.output.namesPlain = regexprep(isr.nodes.output.namesPlain,'\s+','');

function userdata = validate_dataset(userdata,suffix,input_count,output_count)

x_field = ['x' suffix];
y_field = ['y' suffix];
x_present = isfield(userdata,x_field) && ~isempty(userdata.(x_field));
y_present = isfield(userdata,y_field) && ~isempty(userdata.(y_field));

if xor(x_present,y_present)
    error('ISYMREG:IncompleteDataset','Both %s and %s must be supplied together.',x_field,y_field);
end

if ~x_present
    return
end

x = userdata.(x_field);
y = userdata.(y_field);
if isvector(y) && size(y,1) ~= size(x,1) && numel(y) == size(x,1)
    y = y(:);
    userdata.(y_field) = y;
end
if size(x,1) ~= size(y,1) || size(x,2) ~= input_count || ...
        size(y,2) ~= output_count
    error('ISYMREG:DatasetDimensionMismatch','The %s dataset dimensions do not match the training data.',suffix);
end

if any(~isfinite(x(:))) || any(~isfinite(y(:))) || ~isreal(x) || ~isreal(y)
    error('ISYMREG:InvalidDataset','The %s dataset must contain finite real values.',suffix);
end

function value = valid_output_bounds(bounds,output_count)

value = isnumeric(bounds) && ismatrix(bounds) && isreal(bounds) && ...
    ~isempty(bounds) && ~any(isnan(bounds(:)));
if ~value
    return;
end
if isvector(bounds) && numel(bounds) == 2
    normalized = reshape(bounds,1,2);
elseif isequal(size(bounds),[output_count 2])
    normalized = bounds;
else
    value = false;
    return;
end
value = all(normalized(:,1) <= normalized(:,2));

function validate_split_isolation(userdata)

if ~isfield(userdata,'split') || ~isstruct(userdata.split) || ...
        ~isfield(userdata.split,'indices') || ~isstruct(userdata.split.indices)
    return;
end

partition_names = {'train','validation','test'};
partition_indices = cell(1,numel(partition_names));
for partition_index = 1:numel(partition_names)
    name = partition_names{partition_index};
    if ~isfield(userdata.split.indices,name)
        partition_indices{partition_index} = [];
        continue;
    end
    indices = userdata.split.indices.(name);
    if isempty(indices)
        partition_indices{partition_index} = [];
        continue;
    end
    if ~isnumeric(indices) || ~isvector(indices) || ~isreal(indices) || ...
            any(~isfinite(indices(:))) || any(indices(:) < 1) || ...
            any(mod(indices(:),1) ~= 0) || numel(unique(indices(:))) ~= numel(indices)
        error('ISYMREG:InvalidSplitIndices','The %s split indices must be unique positive integers.',name);
    end
    indices = double(indices(:));
    if isfield(userdata,'raw_data') && ~isempty(userdata.raw_data) && ...
            any(indices > size(userdata.raw_data,1))
        error('ISYMREG:InvalidSplitIndices','The %s split indices exceed the raw data size.',name);
    end
    partition_indices{partition_index} = indices;
end

for first_index = 1:numel(partition_indices)-1
    for second_index = first_index+1:numel(partition_indices)
        if ~isempty(intersect(partition_indices{first_index},partition_indices{second_index}))
            error('ISYMREG:OverlappingDatasetPartitions', ...
                'Training, validation, and test split indices must be mutually exclusive.');
        end
    end
end

function value = is_logical_scalar(input)

value = (islogical(input) || isnumeric(input)) && isscalar(input) && ...
    isreal(input) && isfinite(double(input)) && ismember(double(input),[0 1]);

function settings = validate_refinement(settings)

if ~isstruct(settings) || ~isscalar(settings)
    error('ISYMREG:InvalidRefinementConfig', ...
        'isr.evolution.refinement must be a scalar structure.');
end
logical_paths = {'enable';'constants.enable';'pruning.enable'};
for path_index = 1:numel(logical_paths)
    path = strsplit(logical_paths{path_index},'.');
    if numel(path) == 1
        value = settings.(path{1});
        if ~is_logical_scalar(value)
            error('ISYMREG:InvalidRefinementConfig','%s must be a logical scalar.',logical_paths{path_index});
        end
        settings.(path{1}) = logical(value);
    else
        value = settings.(path{1}).(path{2});
        if ~is_logical_scalar(value)
            error('ISYMREG:InvalidRefinementConfig','%s must be a logical scalar.',logical_paths{path_index});
        end
        settings.(path{1}).(path{2}) = logical(value);
    end
end
validateattributes(settings.interval,{'numeric'},{'scalar','integer','positive'});
validateattributes(settings.fraction,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(settings.minimum_candidates,{'numeric'},{'scalar','integer','positive'});
if ~(isnumeric(settings.maximum_candidates) && isscalar(settings.maximum_candidates) && ...
        isreal(settings.maximum_candidates) && ...
        ((isfinite(settings.maximum_candidates) && settings.maximum_candidates >= 1 && ...
        mod(settings.maximum_candidates,1) == 0) || isinf(settings.maximum_candidates)))
    error('ISYMREG:InvalidRefinementConfig', ...
        'maximum_candidates must be a positive integer or Inf.');
end
if settings.maximum_candidates < settings.minimum_candidates
    error('ISYMREG:InvalidRefinementConfig', ...
        'maximum_candidates must not be smaller than minimum_candidates.');
end
validateattributes(settings.maximum_relative_loss,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.constants.max_iterations,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(settings.constants.max_function_evaluations,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(settings.constants.max_constants,{'numeric'}, ...
    {'scalar','positive'});
validateattributes(settings.constants.tolerance,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(settings.constants.minimum_improvement,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.constants.precision,{'numeric'}, ...
    {'scalar','integer','>=',6,'<=',17});
validateattributes(settings.pruning.contribution_threshold,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.pruning.minimum_genes,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(settings.pruning.max_iterations,{'numeric'}, ...
    {'scalar','integer','positive'});

function settings = validate_environmental_selection(settings)

if ~isstruct(settings) || ~isscalar(settings)
    error('ISYMREG:InvalidEnvironmentalConfig', ...
        'isr.selection.environmental must be a scalar structure.');
end
if ~isfield(settings,'enable') || ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidEnvironmentalConfig', ...
        'isr.selection.environmental.enable must be a logical scalar.');
end
settings.enable = logical(settings.enable);
validateattributes(settings.feasibility_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.complexity_violation_scale,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});

function settings = validate_complexity_control(settings)

if ~isstruct(settings) || ~isscalar(settings)
    error('ISYMREG:InvalidComplexityControl', ...
        'isr.evolution.complexity_control must be a scalar structure.');
end
if ~isfield(settings,'enable') || ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidComplexityControl', ...
        'isr.evolution.complexity_control.enable must be a logical scalar.');
end
settings.enable = logical(settings.enable);
if ~isempty(settings.initial_limit)
    validate_complexity_limit(settings.initial_limit,'initial_limit');
end
validate_complexity_limit(settings.minimum_limit,'minimum_limit');
validate_complexity_limit(settings.maximum_limit,'maximum_limit');
if settings.minimum_limit > settings.maximum_limit
    error('ISYMREG:InvalidComplexityControl', ...
        'minimum_limit cannot exceed maximum_limit.');
end
validateattributes(settings.smoothing,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<',1});
validateattributes(settings.target_quantile,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
validateattributes(settings.stagnation_window,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(settings.improvement_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.tighten_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<',1});

function validate_complexity_limit(value,name)

if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ...
        isnan(value) || value < 0
    error('ISYMREG:InvalidComplexityControl', ...
        '%s must be a nonnegative scalar or Inf.',name);
end

function settings = validate_island_config(settings,population_size)

if ~isstruct(settings) || ~isscalar(settings) || ...
        ~isfield(settings,'migration') || ...
        ~isstruct(settings.migration) || ~isscalar(settings.migration)
    error('ISYMREG:InvalidIslandConfig', ...
        'isr.evolution.islands and its migration settings must be scalar structures.');
end
if ~is_logical_scalar(settings.enable) || ...
        ~is_logical_scalar(settings.shuffle_initial)
    error('ISYMREG:InvalidIslandConfig', ...
        'Island enable and shuffle_initial values must be logical scalars.');
end
settings.enable = logical(settings.enable);
settings.shuffle_initial = logical(settings.shuffle_initial);
validateattributes(settings.count,{'numeric'}, ...
    {'scalar','real','finite','integer','positive','<=',population_size});
if settings.enable && settings.count < 2
    error('ISYMREG:InvalidIslandConfig', ...
        'Enabled island evolution requires at least two islands.');
end
validateattributes(settings.migration.interval,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(settings.migration.migrant_count,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
if isstring(settings.migration.topology) && ...
        isscalar(settings.migration.topology)
    settings.migration.topology = char(settings.migration.topology);
end
if ~ischar(settings.migration.topology) || ...
        ~strcmpi(strtrim(settings.migration.topology),'ring')
    error('ISYMREG:InvalidIslandConfig','Only ring migration is supported.');
end
settings.migration.topology = 'ring';

function settings = validate_annealing_config(settings)

if ~isstruct(settings) || ~isscalar(settings) || ...
        ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidAnnealingConfig', ...
        'isr.evolution.annealing must be a scalar structure with logical enable.');
end
settings.enable = logical(settings.enable);
validateattributes(settings.interval,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(settings.fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<=',1});
validateattributes(settings.minimum_candidates,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
if ~(isnumeric(settings.maximum_candidates) && ...
        isscalar(settings.maximum_candidates) && isreal(settings.maximum_candidates) && ...
        ((isfinite(settings.maximum_candidates) && ...
        settings.maximum_candidates >= 1 && ...
        mod(settings.maximum_candidates,1) == 0) || ...
        isinf(settings.maximum_candidates)))
    error('ISYMREG:InvalidAnnealingConfig', ...
        'maximum_candidates must be a positive integer or Inf.');
end
if settings.maximum_candidates < settings.minimum_candidates
    error('ISYMREG:InvalidAnnealingConfig', ...
        'maximum_candidates must not be smaller than minimum_candidates.');
end
validateattributes(settings.steps,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(settings.initial_temperature,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.cooling_rate,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<=',1});
validateattributes(settings.minimum_temperature,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.complexity_weight,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
if settings.minimum_temperature > settings.initial_temperature
    error('ISYMREG:InvalidAnnealingConfig', ...
        'minimum_temperature cannot exceed initial_temperature.');
end

function settings = validate_operator_adaptation_config(settings)

if ~isstruct(settings) || ~isscalar(settings) || ...
        ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidOperatorAdaptationConfig', ...
        'isr.evolution.operator_adaptation must include a logical enable value.');
end
settings.enable = logical(settings.enable);
validateattributes(settings.learning_rate,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(settings.reward_decay,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<',1});
validateattributes(settings.minimum_operator_probability,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',1/3});
validateattributes(settings.minimum_mutation_probability,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',1/6});
validateattributes(settings.reproduction_reward_weight,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});

function settings = validate_diversity_recovery_config(settings,population_size)

required = {'enable','stagnation_window','improvement_tolerance', ...
    'minimum_unique_fraction','replacement_fraction', ...
    'minimum_replacements','cooldown_generations','maximum_events', ...
    'operator_reset_fraction','complexity_margin', ...
    'complexity_relax_generations','duplicate_attempts', ...
    'feature_seed_fraction'};
if ~isstruct(settings) || ~isscalar(settings) || ...
        ~all(isfield(settings,required)) || ...
        ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidDiversityRecoveryConfig', ...
        'Diversity recovery settings are incomplete or invalid.');
end
settings.enable = logical(settings.enable);
validateattributes(settings.stagnation_window,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(settings.improvement_tolerance,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.minimum_unique_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<=',1});
validateattributes(settings.replacement_fraction,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<',1});
validateattributes(settings.minimum_replacements,{'numeric'}, ...
    {'scalar','real','finite','integer','positive','<',population_size});
validateattributes(settings.cooldown_generations,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
maximum_events = settings.maximum_events;
valid_maximum = isnumeric(maximum_events) && isscalar(maximum_events) && ...
    isreal(maximum_events) && maximum_events >= 0 && ...
    (isinf(maximum_events) || ...
    (isfinite(maximum_events) && mod(maximum_events,1) == 0));
if ~valid_maximum
    error('ISYMREG:InvalidDiversityRecoveryConfig', ...
        'maximum_events must be a nonnegative integer or Inf.');
end
validateattributes(settings.operator_reset_fraction,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});
validateattributes(settings.complexity_margin,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(settings.complexity_relax_generations,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(settings.duplicate_attempts,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
validateattributes(settings.feature_seed_fraction,{'numeric'}, ...
    {'scalar','real','finite','>=',0,'<=',1});

function settings = validate_physical_config( ...
        settings,input_count,output_count,training_count)

required = {'enable','strict','weights','dimensions','monotonicity', ...
    'conservation','output_bounds'};
if ~isstruct(settings) || ~isscalar(settings) || ...
        ~all(isfield(settings,required)) || ...
        ~is_logical_scalar(settings.enable) || ...
        ~is_logical_scalar(settings.strict) || ...
        ~isstruct(settings.weights) || ~isscalar(settings.weights)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'isr.fitness.physical must contain scalar physical constraint settings.');
end
settings.enable = logical(settings.enable);
settings.strict = logical(settings.strict);
component_names = {'dimensions','monotonicity','conservation','output_bounds'};
active_weight = false;
for component_index = 1:numel(component_names)
    name = component_names{component_index};
    if ~isstruct(settings.(name)) || ~isscalar(settings.(name)) || ...
            ~isfield(settings.(name),'enable') || ...
            ~is_logical_scalar(settings.(name).enable)
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Physical component %s requires a logical enable value.',name);
    end
    settings.(name).enable = logical(settings.(name).enable);
    if ~isfield(settings.weights,name) || ...
            ~valid_nonnegative_scalar(settings.weights.(name))
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Physical component %s requires a finite nonnegative weight.',name);
    end
    settings.weights.(name) = double(settings.weights.(name));
    active_weight = active_weight || ...
        (settings.(name).enable && settings.weights.(name) > 0);
end
if settings.enable && ~active_weight
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'At least one enabled physical constraint must have positive weight.');
end
global_probe_count = training_count;
if isfield(settings,'probe_x') && ~isempty(settings.probe_x)
    settings.probe_x = validate_physical_probe( ...
        settings.probe_x,input_count,'isr.fitness.physical.probe_x');
    global_probe_count = size(settings.probe_x,1);
end
settings.dimensions = validate_dimension_config( ...
    settings.dimensions,input_count,output_count);
settings.monotonicity = validate_monotonicity_config( ...
    settings.monotonicity,input_count,output_count);
settings.conservation = validate_conservation_config( ...
    settings.conservation,input_count,output_count,global_probe_count);
if ~isfield(settings.output_bounds,'scale')
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Physical output bounds require a scale field.');
end
settings.output_bounds.scale = normalize_optional_positive_vector( ...
    settings.output_bounds.scale,output_count,'Output-bound scale');

function component = validate_dimension_config(component,input_count,output_count)

required = {'enable','input_dimensions','unknown_policy','coefficient_policy'};
if ~all(isfield(component,required))
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Dimension settings are incomplete.');
end
component.unknown_policy = physical_text_choice( ...
    component.unknown_policy,{'violation','ignore','error'},'unknown_policy');
component.coefficient_policy = physical_text_choice( ...
    component.coefficient_policy,{'dimensionless','explicit','free'}, ...
    'coefficient_policy');
input_dimensions = component.input_dimensions;
if ~isempty(input_dimensions)
    if ~isnumeric(input_dimensions) || ~ismatrix(input_dimensions) || ...
            ~isreal(input_dimensions) || any(~isfinite(input_dimensions(:))) || ...
            size(input_dimensions,1) ~= input_count || ...
            size(input_dimensions,2) < 1
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'input_dimensions must contain one finite row per model input.');
    end
    component.input_dimensions = double(input_dimensions);
elseif component.enable
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Enabled dimension checks require input_dimensions.');
end
if isfield(component,'tolerance') && ~isempty(component.tolerance) && ...
        ~valid_nonnegative_scalar(component.tolerance)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Dimension tolerance must be a finite nonnegative scalar.');
end
if isfield(component,'active_coefficient_tolerance') && ...
        ~isempty(component.active_coefficient_tolerance) && ...
        ~valid_nonnegative_scalar(component.active_coefficient_tolerance)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Active coefficient tolerance must be a finite nonnegative scalar.');
end
if isfield(component,'custom_rules') && ~isempty(component.custom_rules) && ...
        (~isstruct(component.custom_rules) || ~isscalar(component.custom_rules))
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Dimension custom_rules must be a scalar structure.');
end
if isempty(input_dimensions)
    dimension_count = [];
else
    dimension_count = size(input_dimensions,2);
end
matrix_names = {'expected_gene_dimensions','output_dimensions'};
for matrix_index = 1:numel(matrix_names)
    name = matrix_names{matrix_index};
    if ~isfield(component,name) || isempty(component.(name))
        continue;
    end
    value = component.(name);
    if isempty(dimension_count) || ~isnumeric(value) || ~ismatrix(value) || ...
            ~isreal(value) || any(~isfinite(value(:))) || ...
            size(value,2) ~= dimension_count || size(value,1) < 1
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            '%s must have one column per base dimension.',name);
    end
    if strcmp(name,'output_dimensions') && ...
            ~ismember(size(value,1),[1 output_count])
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'output_dimensions must have one shared row or one row per output.');
    end
    component.(name) = double(value);
end
if isfield(component,'coefficient_dimensions') && ...
        ~isempty(component.coefficient_dimensions)
    value = component.coefficient_dimensions;
    if isempty(dimension_count) || ~isnumeric(value) || ~isreal(value) || ...
            any(~isfinite(value(:))) || ndims(value) > 3 || ...
            size(value,1) < 1 || size(value,2) ~= dimension_count || ...
            ~ismember(size(value,3),[1 output_count])
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'coefficient_dimensions must be terms-by-base-dimensions, optionally by outputs.');
    end
    component.coefficient_dimensions = double(value);
elseif strcmp(component.coefficient_policy,'explicit') && ...
        isfield(component,'output_dimensions') && ...
        ~isempty(component.output_dimensions)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Explicit coefficient dimensions are required for output dimension checks.');
end

function component = validate_monotonicity_config(component,input_count,output_count)

if ~isfield(component,'constraints') || ~isstruct(component.constraints)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Monotonicity constraints must be a structure array.');
end
if component.enable && isempty(component.constraints)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Enabled monotonicity checks require at least one constraint.');
end
if isfield(component,'probe_x') && ~isempty(component.probe_x)
    component.probe_x = validate_physical_probe( ...
        component.probe_x,input_count,'Monotonicity probe_x');
end
if isfield(component,'bounds') && ~isempty(component.bounds)
    bounds = component.bounds;
    if ~isnumeric(bounds) || ~isreal(bounds) || ...
            any(~isfinite(bounds(:))) || ...
            ~isequal(size(bounds),[input_count 2]) || ...
            any(bounds(:,1) > bounds(:,2))
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Monotonicity bounds must be input-count-by-two and ordered.');
    end
    component.bounds = double(bounds);
end
positive_names = {'relative_step','absolute_step'};
for name_index = 1:numel(positive_names)
    name = positive_names{name_index};
    if isfield(component,name) && ~isempty(component.(name)) && ...
            ~valid_positive_scalar(component.(name))
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Monotonicity %s must be a positive finite scalar.',name);
    end
end
for constraint_index = 1:numel(component.constraints)
    constraint = component.constraints(constraint_index);
    required = {'input_index','output_index','direction'};
    if ~all(isfield(constraint,required)) || ...
            ~valid_integer_index(constraint.input_index,input_count) || ...
            ~valid_integer_index(constraint.output_index,output_count)
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Every monotonicity constraint requires valid input and output indices.');
    end
    component.constraints(constraint_index).direction = ...
        normalize_monotonicity_direction(constraint.direction);
    if isfield(constraint,'tolerance') && ~isempty(constraint.tolerance) && ...
            ~valid_nonnegative_scalar(constraint.tolerance)
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Monotonicity tolerance must be a finite nonnegative scalar.');
    end
    optional_positive = {'scale','weight'};
    for name_index = 1:numel(optional_positive)
        name = optional_positive{name_index};
        if isfield(constraint,name) && ~isempty(constraint.(name)) && ...
                ~valid_positive_scalar(constraint.(name))
            error('ISYMREG:InvalidPhysicalConstraintConfig', ...
                'Monotonicity %s must be a positive finite scalar.',name);
        end
    end
end

function component = validate_conservation_config( ...
        component,input_count,output_count,default_probe_count)

if ~isfield(component,'linear') || ~isstruct(component.linear) || ...
        ~isfield(component,'functions') || ~isstruct(component.functions)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Conservation laws must be supplied as structure arrays.');
end
probe_count = default_probe_count;
if isfield(component,'probe_x') && ~isempty(component.probe_x)
    component.probe_x = validate_physical_probe( ...
        component.probe_x,input_count,'Conservation probe_x');
    probe_count = size(component.probe_x,1);
end
has_direct_function = isfield(component,'residual_function') && ...
    ~isempty(component.residual_function);
if component.enable && isempty(component.linear) && ...
        isempty(component.functions) && ~has_direct_function
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Enabled conservation checks require at least one law.');
end
for law_index = 1:numel(component.linear)
    law = component.linear(law_index);
    if ~isfield(law,'A') || ~isfield(law,'b')
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Every linear conservation law requires A and b.');
    end
    A = law.A;
    if ~isnumeric(A) || ~ismatrix(A) || isempty(A) || ~isreal(A) || ...
            any(~isfinite(A(:))) || size(A,2) ~= output_count
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Each conservation A matrix must have one column per output.');
    end
    equation_count = size(A,1);
    b = law.b;
    valid_target = isnumeric(b) && ~isempty(b) && isreal(b) && ...
        ~any(~isfinite(b(:))) && (isscalar(b) || ...
        (isvector(b) && numel(b) == equation_count) || ...
        (probe_count > 0 && isequal(size(b),[probe_count equation_count])));
    if ~valid_target
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Conservation b must be scalar, one value per equation, or one row per probe sample.');
    end
    component.linear(law_index).A = double(A);
    component.linear(law_index).b = double(b);
    if isfield(law,'scale') && ~isempty(law.scale)
        component.linear(law_index).scale = normalize_positive_vector( ...
            law.scale,equation_count,'Conservation scale');
    end
    if isfield(law,'equation_weights') && ~isempty(law.equation_weights)
        weights = normalize_nonnegative_vector( ...
            law.equation_weights,equation_count,'Conservation equation weights');
        if sum(weights) <= 0
            error('ISYMREG:InvalidPhysicalConstraintConfig', ...
                'At least one conservation equation weight must be positive.');
        end
        component.linear(law_index).equation_weights = weights;
    end
    validate_optional_positive_field(law,'weight','Conservation weight');
    validate_optional_text_field(law,'name','Conservation name');
end
for law_index = 1:numel(component.functions)
    law = component.functions(law_index);
    if ~isfield(law,'residual_function') || ...
            ~isa(law.residual_function,'function_handle')
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Every functional conservation law requires a residual function handle.');
    end
    validate_optional_positive_array(law,'scale','Functional residual scale');
    validate_optional_positive_field(law,'weight','Functional conservation weight');
    validate_optional_text_field(law,'name','Functional conservation name');
end
if has_direct_function
    if ~isa(component.residual_function,'function_handle')
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            'Conservation residual_function must be a function handle.');
    end
    validate_optional_positive_array(component,'scale','Functional residual scale');
    validate_optional_positive_field(component,'weight','Functional conservation weight');
    validate_optional_text_field(component,'name','Functional conservation name');
end

function settings = validate_active_learning_config( ...
        settings,input_count,output_count,regression_model)

required = {'enable','candidate_inputs','batch_size','input_scale', ...
    'training_inputs','training_input_scale','output_weights','output_scale', ...
    'output_names','disagreement_weight','novelty_weight','diversity_weight', ...
    'exclude_training','duplicate_tolerance','feasible_only', ...
    'feasibility_tolerance','max_committee_size'};
if ~isstruct(settings) || ~isscalar(settings) || ...
        ~all(isfield(settings,required)) || ~is_logical_scalar(settings.enable)
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'isr.active_learning must contain complete scalar settings.');
end
settings.enable = logical(settings.enable);
if settings.enable && ~regression_model
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'Active learning requires regression fitness.');
end
settings.input_scale = active_learning_scale(settings.input_scale,'input_scale');
settings.training_input_scale = active_learning_scale( ...
    settings.training_input_scale,'training_input_scale');
settings.candidate_inputs = validate_active_learning_inputs( ...
    settings.candidate_inputs,input_count,settings.enable,'candidate_inputs');
settings.training_inputs = validate_active_learning_inputs( ...
    settings.training_inputs,input_count,false,'training_inputs');
if strcmp(settings.training_input_scale,'raw') && isempty(settings.training_inputs)
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'Raw training_input_scale requires explicit training_inputs.');
end
logical_names = {'exclude_training','feasible_only'};
for name_index = 1:numel(logical_names)
    name = logical_names{name_index};
    if ~is_logical_scalar(settings.(name))
        error('ISYMREG:InvalidActiveLearningConfig', ...
            'isr.active_learning.%s must be a logical scalar.',name);
    end
    settings.(name) = logical(settings.(name));
end
if ~valid_positive_integer(settings.batch_size)
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'batch_size must be a positive integer.');
end
if ~valid_nonnegative_scalar(settings.duplicate_tolerance)
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'duplicate_tolerance must be a finite nonnegative scalar.');
end
weight_names = {'disagreement_weight','novelty_weight','diversity_weight'};
weight_sum = 0;
for name_index = 1:numel(weight_names)
    name = weight_names{name_index};
    if ~valid_nonnegative_scalar(settings.(name))
        error('ISYMREG:InvalidActiveLearningConfig', ...
            'Active-learning acquisition weights must be finite and nonnegative.');
    end
    settings.(name) = double(settings.(name));
    weight_sum = weight_sum+settings.(name);
end
if weight_sum <= 0
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'At least one active-learning acquisition weight must be positive.');
end
if ~isempty(settings.feasibility_tolerance) && ...
        ~valid_nonnegative_scalar(settings.feasibility_tolerance)
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'feasibility_tolerance must be empty or a finite nonnegative scalar.');
end
maximum = settings.max_committee_size;
if ~(isnumeric(maximum) && isscalar(maximum) && isreal(maximum) && ...
        ((isfinite(maximum) && maximum >= 1 && mod(maximum,1) == 0) || ...
        (isinf(maximum) && maximum > 0)))
    error('ISYMREG:InvalidActiveLearningConfig', ...
        'max_committee_size must be a positive integer or Inf.');
end
overrides = struct;
output_fields = {'output_weights','output_scale','output_names'};
for field_index = 1:numel(output_fields)
    name = output_fields{field_index};
    if ~isempty(settings.(name))
        overrides.(name) = settings.(name);
    end
end
try
    output_options = isymreg_regression_output_options( ...
        struct,output_count,overrides);
catch exception
    error('ISYMREG:InvalidActiveLearningConfig','%s',exception.message);
end
if ~isempty(settings.output_weights)
    settings.output_weights = output_options.output_weights;
end
if ~isempty(settings.output_scale)
    settings.output_scale = output_options.output_scale;
end
if ~isempty(settings.output_names)
    settings.output_names = output_options.output_names;
end

function count = configuration_training_count(isr)

count = 0;
if isfield(isr,'userdata') && isstruct(isr.userdata) && ...
        isfield(isr.userdata,'xtrain') && isnumeric(isr.userdata.xtrain)
    count = size(isr.userdata.xtrain,1);
end

function value = validate_physical_probe(value,input_count,label)

if ~isnumeric(value) || ~ismatrix(value) || isempty(value) || ...
        ~isreal(value) || any(~isfinite(value(:))) || ...
        size(value,2) ~= input_count
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        '%s must be a finite matrix with one column per input.',label);
end
value = double(value);

function value = normalize_optional_positive_vector(value,count,label)

if isempty(value)
    return;
end
value = normalize_positive_vector(value,count,label);

function value = normalize_positive_vector(value,count,label)

if isnumeric(value) && isscalar(value)
    value = repmat(double(value),1,count);
end
if ~isnumeric(value) || ~isvector(value) || numel(value) ~= count || ...
        ~isreal(value) || any(~isfinite(value(:))) || any(value(:) <= 0)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        '%s must contain one positive finite value per item.',label);
end
value = reshape(double(value),1,[]);

function value = normalize_nonnegative_vector(value,count,label)

if isnumeric(value) && isscalar(value)
    value = repmat(double(value),1,count);
end
if ~isnumeric(value) || ~isvector(value) || numel(value) ~= count || ...
        ~isreal(value) || any(~isfinite(value(:))) || any(value(:) < 0)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        '%s must contain one finite nonnegative value per item.',label);
end
value = reshape(double(value),1,[]);

function validate_optional_positive_field(record,name,label)

if isfield(record,name) && ~isempty(record.(name)) && ...
        ~valid_positive_scalar(record.(name))
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        '%s must be a positive finite scalar.',label);
end

function validate_optional_positive_array(record,name,label)

if isfield(record,name) && ~isempty(record.(name))
    value = record.(name);
    if ~isnumeric(value) || ~isvector(value) || ~isreal(value) || ...
            any(~isfinite(value(:))) || any(value(:) <= 0)
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            '%s must contain positive finite values.',label);
    end
end

function validate_optional_text_field(record,name,label)

if isfield(record,name) && ~isempty(record.(name))
    value = record.(name);
    if isstring(value) && isscalar(value)
        value = char(value);
    end
    if ~ischar(value) || size(value,1) ~= 1 || isempty(strtrim(value))
        error('ISYMREG:InvalidPhysicalConstraintConfig', ...
            '%s must be a nonempty text scalar.',label);
    end
end

function value = physical_text_choice(value,allowed,name)

if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) ~= 1
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        '%s must be a text scalar.',name);
end
value = lower(strtrim(value));
if ~ismember(value,allowed)
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Unsupported %s value.',name);
end

function direction = normalize_monotonicity_direction(value)

if isnumeric(value) && isscalar(value) && isreal(value) && ...
        isfinite(value) && ismember(value,[-1 1])
    if value > 0
        direction = 'increasing';
    else
        direction = 'decreasing';
    end
    return;
end
if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) ~= 1
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Monotonicity direction must be increasing, decreasing, 1, or -1.');
end
value = lower(strtrim(value));
if ismember(value,{'increasing','increase','nondecreasing','positive'})
    direction = 'increasing';
elseif ismember(value,{'decreasing','decrease','nonincreasing','negative'})
    direction = 'decreasing';
else
    error('ISYMREG:InvalidPhysicalConstraintConfig', ...
        'Monotonicity direction is unsupported.');
end

function value = active_learning_scale(value,name)

if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) ~= 1
    error('ISYMREG:InvalidActiveLearningConfig', ...
        '%s must be a text scalar.',name);
end
value = lower(strtrim(value));
if ~ismember(value,{'model','raw'})
    error('ISYMREG:InvalidActiveLearningConfig', ...
        '%s must be model or raw.',name);
end

function value = validate_active_learning_inputs(value,input_count,required,name)

if isempty(value)
    if required
        error('ISYMREG:InvalidActiveLearningConfig', ...
            'Enabled active learning requires candidate_inputs.');
    end
    return;
end
if ~isnumeric(value) || ~ismatrix(value) || ~isreal(value) || ...
        any(~isfinite(value(:))) || size(value,2) ~= input_count
    error('ISYMREG:InvalidActiveLearningConfig', ...
        '%s must be finite with one column per model input.',name);
end
value = double(value);

function value = valid_nonnegative_scalar(value)

value = isnumeric(value) && isscalar(value) && isreal(value) && ...
    isfinite(value) && value >= 0;

function value = valid_positive_scalar(value)

value = valid_nonnegative_scalar(value) && value > 0;

function value = valid_positive_integer(value)

value = valid_positive_scalar(value) && mod(value,1) == 0;

function value = valid_integer_index(value,maximum)

value = valid_positive_integer(value) && value <= maximum;
