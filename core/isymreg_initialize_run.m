function isr = isymreg_initialize_run(isr)

[isr.info.toolbox.symbolic, isr.info.toolbox.parallel, isr.info.toolbox.stats] = isymreg_toolbox_check;

isr = procadfs(isr);

isr = procfuncnodes(isr);

if  isr.nodes.inputs.num_inp == 0 && isr.nodes.const.p_ERC == 0 && ...
        isempty(find(isr.nodes.functions.arity(logical(isr.nodes.functions.active)) == 0, 1))
    error('No terminals (inputs, constants or zero arity functions) have been defined for this run.');
end

isr = prepare_run_baseline(isr);
isr = clear_derived_fitness(isr);

isr.state.count = 1;
isr.state.init_val = false;
isr.state.best.fitness = [];
isr.state.best.individual = [];
isr.state.run_completed = false;
isr.state.current_individual = [];
isr.state.std_devfitness = [];
isr.state.terminate = false;
isr.state.force_compute_theta = false;
isr.fitness.returnvalues = cell(isr.runcontrol.pop_size,1);

if ~isfield(isr,'results') || ~isstruct(isr.results)
    isr.results = struct;
end
stale_result_fields = {'valbest','testbest','selected','selection','test_audit', ...
    'hall_of_fame','refinement','environmental_selection','complexity_control', ...
    'active_learning','cache','search_evaluations'};
stale_result_fields = [stale_result_fields ...
    {'annealing','operator_adaptation','island_evolution','physical_constraints', ...
    'diversity_recovery'}];
stale_result_fields = stale_result_fields(isfield(isr.results,stale_result_fields));
if ~isempty(stale_result_fields)
    isr.results = rmfield(isr.results,stale_result_fields);
end
isr.results.hall_of_fame = isymreg_empty_hall_of_fame(isr);
isr.results.search_evaluations = struct('population_slots',0, ...
    'fitness_calls',0,'fitness_cache_hits',0,'generations',0);
stale_state_fields = {'environmental_selection','complexity_control', ...
    'active_parent_pool','population_hashes','population_lineage', ...
    'population_details','island_assignments','parent_island_assignments', ...
    'offspring_island_assignments','offspring_genetic_lineage','islands', ...
    'island_diagnostics','operator_adaptation','annealing', ...
    'annealing_diagnostics','physical_constraints','refinement','lineage', ...
    'meanfitness','terminationReason','diversity_recovery'};
stale_state_fields = stale_state_fields(isfield(isr.state,stale_state_fields));
if ~isempty(stale_state_fields)
    isr.state = rmfield(isr.state,stale_state_fields);
end

isr.operators.mutation.cumsum_mutate_par = cumsum(isr.operators.mutation.mutate_par);

isr.results.history.bestfitness = zeros(isr.runcontrol.num_gen,1);
isr.results.history.meanfitness = zeros(isr.runcontrol.num_gen,1);
isr.results.history.std_devfitness = zeros(isr.runcontrol.num_gen,1);
isr.results.history.about = 'Fitness on training data';
if isfield(isr.results.history,'valfitness')
    isr.results.history = rmfield(isr.results.history,'valfitness');
end
isr.results.history = orderfields(isr.results.history);

isr.results.best.fitness = [];
isr.results.best.individual = [];
isr.results.best.returnvalues = [];
isr.results.best.foundatgen = [];
isr.results.best.about = 'Best individual on training data';
isr.results.best = orderfields(isr.results.best);

isr.fitness.values = zeros(isr.runcontrol.pop_size,1);
isr.fitness.complexity = zeros(isr.runcontrol.pop_size,1);
isr = initialize_evaluator_cache(isr);

if isymreg_is_regression_fitness(isr) && ~isfield(isr.userdata,'bootSampleSize')
    isr.userdata.bootSampleSize = size(isr.userdata.ytrain,1);
end

if isr.runcontrol.usecache
    isr = initcache(isr);
end

if ~isr.runcontrol.quiet
    fns = [' ' strjoin(isr.nodes.functions.active_name_UC,' ')];

    if isr.selection.tournament.lex_pressure
        lex_inf = 'True';
    else
        lex_inf = 'False';
    end

    disp(' ');
    disp('-------------------------------------------------------------------------');
    disp('ISYMREG');
    disp('Symbolic data mining platform for MATLAB evolved');
    disp(' ');
    disp('-------------------------------------------------------------------------- ');
    disp(' ');
    disp('Run parameters');
    disp('--------------');
    disp(['Population size:         ' int2str(isr.runcontrol.pop_size)]);
    disp(['Number of generations:   ' int2str(isr.runcontrol.num_gen)]);
    disp(['Number of runs:          ' int2str(isr.runcontrol.runs)]);

    if isr.runcontrol.parallel.auto
        disp('Parallel mode :          auto ');
    elseif isr.runcontrol.parallel.enable
        disp('Parallel mode :          manual ');
    else
        disp('Parallel mode :          off ');
    end

    if isr.selection.tournament.p_pareto == 0
        disp('Tournament type:         regular');
    else
        disp(['Tournament type:         Pareto (probability = ' ...
            num2str(isr.selection.tournament.p_pareto) ')']);
    end

    disp(['Tournament size:         ' int2str(isr.selection.tournament.size)]);
    disp(['Elite fraction:          ' num2str(isr.selection.elite_fraction)]);

    if isr.runcontrol.usecache
        disp('Fitness cache:           enabled');
    else
        disp('Fitness cache:           disabled');
    end

    disp(['Lexicographic selection: ' lex_inf]);
    disp(['Max tree depth:          ' int2str(isr.treedef.max_depth)]);
    disp(['Max nodes per tree:      ' int2str(isr.treedef.max_nodes)]);
    disp(['Using function set:     ' fns]);

    if isr.nodes.adf.use
        disp('List of ADF functions:');
        for k=1:length(isr.nodes.adf.name)
           disp(['   ' isr.nodes.adf.name{k} ': ' isr.nodes.adf.eval{k}]);
        end
    end

    if isr.evolution.rules.use
        disp('Using evolutionary rules:');
        for k=1:length(isr.evolution.rules.sets)
            the_rule = isr.evolution.rules.sets{k};
            disp(['   ' func2str(the_rule{1})]);
        end
    end

    disp(['Number of inputs:        ' int2str(isr.nodes.inputs.num_inp)]);

    if isr.genes.multigene
        disp(['Max genes:               ' int2str(isr.genes.max_genes)]);
    end

    if ~isr.nodes.const.p_ERC
        disp('Using no constants');
    else
        disp(['Constants range:         [' num2str(isr.nodes.const.range) ']']);
    end

    if isr.nodes.pconst.p_PRC < eps
        disp('Using no preset constants');
    else
        disp(['Preset Constants array:  [' sprintf('%.2f ', isr.nodes.pconst.set) ']']);
    end

    if isr.fitness.complexityMeasure
        disp('Complexity measure:      expressional');
    else
        disp('Complexity measure:      node count');
    end

    disp(['Fitness function:        ' func2str(isr.fitness.fitfun) '.m']);
    disp(' ');
end

isr = isymreg_initialize_parallel(isr);

isr.info.startTime = datestr(now,0);

isr.state.runTimeElapsed = 0;

function isr=procadfs(isr)

exprs = isr.nodes.adf.expr;
numExprs = length(exprs);
if isempty(exprs)
    isr.nodes.adf.use = false;
    return;
end
isr.nodes.adf.use = true;

adfname = 'adf';
use_auto_adf_names = false;

if ~isfield(isr.nodes.adf, 'name') || isempty(isr.nodes.adf.name)
    isr.nodes.adf.name = cell(1,numExprs);
    use_auto_adf_names = true;
end

isr.nodes.adf.eval = cell(1,numExprs);
isr.nodes.adf.seed = cell(1,numExprs);
for k=1:numExprs
    [fcn, ~, ~, seed] = isymreg_parse_adf(exprs{k});
    if use_auto_adf_names, isr.nodes.adf.name{k} = [adfname num2str(k)]; end
    isr.nodes.adf.eval{k} = fcn;
    isr.nodes.adf.seed{k} = seed;
end

if ~isfield(isr.nodes.adf,'active') || isempty(isr.nodes.adf.active)
    isr.nodes.adf.active = ones(1,length(isr.nodes.adf.name));
end

function_names = isr.nodes.functions.name(:)';
lower_function_names = cellfun(@lower,function_names,'UniformOutput',false);
lower_adf_names = cellfun(@lower,isr.nodes.adf.name(:)','UniformOutput',false);
keep_functions = ~ismember(lower_function_names,lower_adf_names);
if isfield(isr.nodes.functions,'active') && ...
        numel(isr.nodes.functions.active) == numel(function_names)
    isr.nodes.functions.active = isr.nodes.functions.active(keep_functions);
end
if isfield(isr.nodes.functions,'pure') && ...
        numel(isr.nodes.functions.pure) == numel(function_names)
    isr.nodes.functions.pure = isr.nodes.functions.pure(keep_functions);
end
function_names = function_names(keep_functions);
isr.nodes.functions.name = [function_names isr.nodes.adf.name(:)'];
if isfield(isr.nodes.functions,'pure') && ...
        numel(isr.nodes.functions.pure) == numel(function_names)
    isr.nodes.functions.pure = [isr.nodes.functions.pure true(1,numExprs)];
end

funcs = {};
for k=1:numExprs
    out = regexp(exprs{k}, '([A-Za-z0-9\_]+)( *)?\(', 'tokens');
    for l=1:numel(out)
        part = out{l};
        funcs{end+1} = part{1};
    end
end

isr.nodes.adf.syms = unique(funcs);

function isr=procfuncnodes(isr)

for i = 1:length(isr.nodes.functions.name)
    adf_index = [];
    if isr.nodes.adf.use
        adf_index = find(strcmpi(isr.nodes.adf.name,isr.nodes.functions.name{i}),1);
    end
    if isempty(adf_index)
        arity = nargin(isr.nodes.functions.name{i});
    else
        formal_tokens = unique(regexp(isr.nodes.adf.expr{adf_index}, ...
            '[$#?][0-9]+','match'));
        arity = numel(formal_tokens);
    end

    if arity == -1
        error(['The function ' isr.nodes.functions.name{i} ...
            ' may not be used (directly) as a function node because it has a variable number of arguments.']);
    end

    isr.nodes.functions.arity(i) = arity;
end
isr.nodes.functions.arity = ...
    isr.nodes.functions.arity(1:numel(isr.nodes.functions.name));

if ~isfield(isr.nodes.functions,'active') || isempty(isr.nodes.functions.active)
    isr.nodes.functions.active = ones(1,length(isr.nodes.functions.name)-length(isr.nodes.adf.name));
end

if isr.nodes.adf.use
    isr.nodes.functions.active = [isr.nodes.functions.active isr.nodes.adf.active];
end

isr.nodes.functions.active = logical(isr.nodes.functions.active);

isr.nodes.functions.num_active = numel(find(isr.nodes.functions.active));
if isr.nodes.functions.num_active > 22
    error('Maximum number of active functions allowed is 22');
end

if isr.nodes.adf.use
   isr.nodes.adf.num_active = numel(find(isr.nodes.adf.active));
end

charnum = 96; skip = 0;
for i=1:isr.nodes.functions.num_active
    while true
        if (charnum+i+skip)==101 || (charnum+i+skip)==105 || (charnum+i+skip)==106 || (charnum+i+skip)==120
            skip = skip + 1;
        else
            break
        end

    end
    afid(i) = char(charnum+i+skip);
end

isr.nodes.functions.afid = afid;

if numel(isr.nodes.functions.name) ~= numel(isr.nodes.functions.active)
    error('There must be the same number of entries in isr.nodes.functions.name and isr.nodes.functions.active. Check your config file.');
end

if isr.nodes.adf.use
    use_seeds = {};
    the_seeds = cell(isr.nodes.adf.num_active,1);
    [the_seeds{:}] = deal(isr.nodes.adf.seed{logical(isr.nodes.adf.active)});
    seedind = isr.nodes.functions.num_active - isr.nodes.adf.num_active;
    seedstr = '';
    for k=1:length(the_seeds)
        use_seeds{k} = [isr.nodes.functions.afid(seedind+k) the_seeds{k}];
        seedstr = [seedstr isr.nodes.functions.afid(seedind+k)];
    end
    isr.nodes.adf.use_seeds = use_seeds;
    isr.nodes.adf.seed_str = seedstr;
end

temp = cell(isr.nodes.functions.num_active,1);
[temp{:}] = deal(isr.nodes.functions.name{isr.nodes.functions.active});
[isr.nodes.functions.active_name_UC] = upper(temp);

active_ar = (isr.nodes.functions.arity(isr.nodes.functions.active));
fun_argt0 = active_ar > 0;
fun_areq0 =~ fun_argt0;

isr.nodes.functions.afid_argt0 = isr.nodes.functions.afid(fun_argt0);
isr.nodes.functions.afid_areq0 = isr.nodes.functions.afid(fun_areq0);
isr.nodes.functions.arity_argt0 = active_ar(fun_argt0);

isr.nodes.functions.fun_lengthargt0 = numel(isr.nodes.functions.afid_argt0);
isr.nodes.functions.fun_lengthareq0 = numel(isr.nodes.functions.afid_areq0);

function isr = initcache(isr)

isr.fitness.cache = containers.Map('keytype','uint32','valuetype','any');

function isr = initialize_evaluator_cache(isr)

settings = isr.runcontrol.cache;
if settings.reset_each_run
    isymreg_evaluation_cache('reset','',[],settings.max_gene_bytes);
    isymreg_ast_cache('reset','',[],settings.max_ast_entries);
end
settings.dataset_hashes = struct;
if isr.runcontrol.usecache && settings.gene_outputs && isymreg_is_regression_fitness(isr)
    partitions = isymreg_dataset_partitions(isr,{'train','validation'});
    for partition_index = 1:numel(partitions)
        if partitions(partition_index).available
            settings.dataset_hashes.(partitions(partition_index).key) = ...
                isymreg_hash_numeric_data(partitions(partition_index).inputs);
        end
    end
end
isr.runcontrol.cache = settings;

function isr = prepare_run_baseline(isr)

if ~isfield(isr,'state') || ~isstruct(isr.state) || ~isscalar(isr.state)
    isr.state = struct;
end
if ~isfield(isr.state,'run_baseline') || ...
        ~isstruct(isr.state.run_baseline) || ...
        ~isscalar(isr.state.run_baseline)
    isr.state.run_baseline = struct;
end
baseline = isr.state.run_baseline;
if ~isfield(baseline,'operators') || ...
        ~valid_operator_baseline(baseline.operators)
    baseline.operators = capture_operator_baseline(isr);
end
isr.operators.mutation.p_mutate = baseline.operators.p_mutate;
isr.operators.crossover.p_cross = baseline.operators.p_cross;
isr.operators.directrepro.p_direct = baseline.operators.p_direct;
isr.operators.mutation.mutate_par = baseline.operators.mutate_par;

current_names = fieldnames(isr.fitness);
derived_names = derived_fitness_fields(isr);
if ~isfield(baseline,'fitness_configuration_fields') || ...
        ~iscellstr(baseline.fitness_configuration_fields)
    baseline.fitness_configuration_fields = setdiff( ...
        current_names,derived_names,'stable');
else
    baseline.fitness_configuration_fields = ...
        baseline.fitness_configuration_fields(:);
    previous_count = previous_population_size(isr);
    new_names = setdiff(current_names, ...
        [baseline.fitness_configuration_fields(:);derived_names(:)],'stable');
    for name_index = 1:numel(new_names)
        name = new_names{name_index};
        if ~is_population_aligned(isr.fitness.(name),previous_count)
            baseline.fitness_configuration_fields{end+1,1} = name;
        end
    end
end
isr.state.run_baseline = baseline;

function baseline = capture_operator_baseline(isr)

baseline = struct( ...
    'p_mutate',isr.operators.mutation.p_mutate, ...
    'p_cross',isr.operators.crossover.p_cross, ...
    'p_direct',isr.operators.directrepro.p_direct, ...
    'mutate_par',isr.operators.mutation.mutate_par);

function valid = valid_operator_baseline(baseline)

valid = isstruct(baseline) && isscalar(baseline) && ...
    all(isfield(baseline,{'p_mutate','p_cross','p_direct','mutate_par'})) && ...
    isnumeric(baseline.p_mutate) && isscalar(baseline.p_mutate) && ...
    isnumeric(baseline.p_cross) && isscalar(baseline.p_cross) && ...
    isnumeric(baseline.p_direct) && isscalar(baseline.p_direct) && ...
    isnumeric(baseline.mutate_par) && isrow(baseline.mutate_par);

function isr = clear_derived_fitness(isr)

baseline_names = {};
if isfield(isr,'state') && isstruct(isr.state) && ...
        isfield(isr.state,'run_baseline') && ...
        isstruct(isr.state.run_baseline) && ...
        isfield(isr.state.run_baseline,'fitness_configuration_fields')
    baseline_names = isr.state.run_baseline.fitness_configuration_fields;
end
current_names = fieldnames(isr.fitness);
remove_names = union(derived_fitness_fields(isr), ...
    setdiff(current_names,baseline_names,'stable'),'stable');
remove_names = remove_names(isfield(isr.fitness,remove_names));
if ~isempty(remove_names)
    isr.fitness = rmfield(isr.fitness,remove_names);
end

function names = derived_fitness_fields(isr)

names = {'values','returnvalues','complexity','cache','objectives', ...
    'objective_names','objective_directions','objectives_normalized', ...
    'constraint_violation','external_constraint_violation','violation', ...
    'violations','hash','hashes','model_hash','model_hashes', ...
    'population_hash','population_hashes','lineage','population_lineage', ...
    'pareto_rank','rank','crowding','crowding_distance','nodecount', ...
    'node_count','physical_violation','physical_diagnostics', ...
    'output_bound_violation','r2train','r2val','r2test','fold_errors', ...
    'diagnostics','metadata'};
names = names(:);
current_names = fieldnames(isr.fitness);
for name_index = 1:numel(current_names)
    name = current_names{name_index};
    if startsWith(name,'physical_') || startsWith(name,'objective_') || ...
            startsWith(name,'population_') || startsWith(name,'r2') || ...
            contains(name,'violation') || contains(name,'crowding') || ...
            contains(name,'pareto_rank') || contains(name,'lineage') || ...
            endsWith(name,'_hash') || endsWith(name,'_hashes') || ...
            contains(name,'diagnostic')
        names{end+1,1} = name;
    end
end
if isfield(isr,'state') && isstruct(isr.state) && ...
        isfield(isr.state,'population_details')
    details = isr.state.population_details;
    if isstruct(details)
        details = arrayfun(@(value) value,details(:),'UniformOutput',false);
    elseif iscell(details)
        details = details(:);
    else
        details = {};
    end
    for detail_index = 1:numel(details)
        detail = details{detail_index};
        if isstruct(detail) && isscalar(detail) && ...
                isfield(detail,'fitness_fields') && ...
                isstruct(detail.fitness_fields)
            names = [names;fieldnames(detail.fitness_fields)];
        end
    end
end
names = unique(names,'stable');

function count = previous_population_size(isr)

count = [];
if isfield(isr.fitness,'values') && ~isempty(isr.fitness.values)
    count = numel(isr.fitness.values);
elseif isfield(isr,'pop') && iscell(isr.pop) && ~isempty(isr.pop)
    count = numel(isr.pop);
elseif isfield(isr,'runcontrol') && isfield(isr.runcontrol,'pop_size')
    count = isr.runcontrol.pop_size;
end
if ~isnumeric(count) || ~isscalar(count) || ~isfinite(count) || count < 1
    count = [];
else
    count = floor(double(count));
end

function aligned = is_population_aligned(value,population_size)

aligned = false;
if isempty(population_size) || population_size == 1
    return
end
if isnumeric(value) || islogical(value) || iscell(value) || isstring(value)
    aligned = (isvector(value) && numel(value) == population_size) || ...
        (~isvector(value) && size(value,1) == population_size);
elseif isstruct(value)
    aligned = numel(value) == population_size;
elseif ischar(value)
    aligned = size(value,1) == population_size;
end
