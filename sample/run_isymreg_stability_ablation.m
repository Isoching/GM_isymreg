function benchmark = run_isymreg_stability_ablation(options)

if nargin < 1 || isempty(options)
    options = struct;
elseif ischar(options) || (isstring(options) && isscalar(options))
    options = struct('profile',options);
elseif ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidStabilityOptions', ...
        'Stability-ablation options must be a scalar structure or profile name.');
end
profile = option_value(options,'profile','formal');
profile = normalize_profile(profile);
maximum_new_runs = option_value(options,'maximum_new_runs',Inf);
baseline_reference = option_value(options,'baseline_reference','');
report_only = option_value(options,'report_only',false);
intervention_mode = normalize_intervention_mode( ...
    option_value(options,'intervention_mode','bundle'));
validateattributes(maximum_new_runs,{'numeric'}, ...
    {'scalar','real','positive'});
valid_report_only = (islogical(report_only) && isscalar(report_only)) || ...
    (isnumeric(report_only) && isscalar(report_only) && ...
    isreal(report_only) && isfinite(report_only) && ...
    (report_only == 0 || report_only == 1));
if ~valid_report_only
    error('ISYMREG:InvalidStabilityOptions', ...
        'The report_only option must be a scalar logical value.');
end
report_only = logical(report_only);
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));
sample = isymreg_load_project_sample();
protocol = build_protocol(repository_root,sample,profile,intervention_mode);
if report_only
    benchmark = render_existing_report(protocol,sample);
    return;
end
if exist(protocol.output_folder,'dir') ~= 7
    mkdir(protocol.output_folder);
end

arms = {'baseline','recovery'};
run_count = numel(protocol.seeds)*numel(arms);
rows = repmat(empty_run_row,run_count,1);
details = repmat(empty_run_detail,run_count,1);
completed = false(run_count,1);
checkpoint_file = fullfile(protocol.output_folder, ...
    'ISYMREG_stability_ablation_checkpoint.mat');
if exist(checkpoint_file,'file') == 2
    saved = load(checkpoint_file,'checkpoint');
    validate_checkpoint(saved.checkpoint,protocol,run_count);
    rows = saved.checkpoint.rows;
    details = saved.checkpoint.details;
    completed = saved.checkpoint.completed;
elseif ~isempty(baseline_reference)
    [rows,details,completed] = load_baseline_reference( ...
        baseline_reference,protocol,rows,details,completed,arms);
end
new_run_count = 0;
for seed_index = 1:numel(protocol.seeds)
    seed = protocol.seeds(seed_index);
    pair_indices = (seed_index-1)*numel(arms)+(1:numel(arms));
    for arm_index = 1:numel(arms)
        arm = arms{arm_index};
        row_index = (seed_index-1)*numel(arms)+arm_index;
        if completed(row_index)
            continue;
        end
        configuration = @(isr) stability_configuration(isr,arm,protocol);
        run_timer = tic;
        isr = isymreg_run(configuration,seed);
        runtime_seconds = toc(run_timer);
        validate_training_only_run(isr,protocol,arm,seed);
        [rows(row_index),details(row_index)] = build_run_result( ...
            isr,protocol,arm,seed,runtime_seconds);
        fprintf('%s seed=%d training RMSE=%.8g raw RMSE=%.8g slots=%.0f runtime=%.3f s\n', ...
            upper(arm),seed,rows(row_index).training_best_model_scale_rmse, ...
            rows(row_index).training_best_original_rmse, ...
            rows(row_index).population_slots,rows(row_index).runtime_seconds);
        completed(row_index) = true;
        checkpoint = build_checkpoint( ...
            protocol,rows,details,completed);
        save(checkpoint_file,'checkpoint','-v7.3');
        new_run_count = new_run_count+1;
        if new_run_count >= maximum_new_runs
            break;
        end
    end
    if all(completed(pair_indices))
        validate_paired_budget(rows(pair_indices),protocol,seed);
    end
    if new_run_count >= maximum_new_runs
        break;
    end
end
if ~all(completed)
    benchmark.schema_version = 1;
    benchmark.status = 'partial';
    benchmark.protocol = protocol;
    benchmark.runs = rows;
    benchmark.details = details;
    benchmark.completed = completed;
    benchmark.checkpoint_file = checkpoint_file;
    return;
end

aggregate = build_aggregate(rows,protocol);
csv_file = fullfile(protocol.output_folder,'ISYMREG_stability_ablation.csv');
mat_file = fullfile(protocol.output_folder,'ISYMREG_stability_ablation.mat');
report_file = fullfile(protocol.output_folder,'ISYMREG_stability_ablation.html');
writetable(struct2table(rows),csv_file);

benchmark.schema_version = 1;
benchmark.status = 'complete';
benchmark.protocol = protocol;
benchmark.generated_at = datestr(now,30);
benchmark.runs = rows;
benchmark.details = details;
benchmark.aggregate = aggregate;
benchmark.csv_file = csv_file;
benchmark.mat_file = mat_file;
benchmark.report_file = report_file;
save(mat_file,'benchmark','-v7.3');
write_report(report_file,benchmark,sample);
if exist(checkpoint_file,'file') == 2
    delete(checkpoint_file);
end

end

function benchmark = render_existing_report(protocol,sample)

mat_file = fullfile(protocol.output_folder, ...
    'ISYMREG_stability_ablation.mat');
report_file = fullfile(protocol.output_folder, ...
    'ISYMREG_stability_ablation.html');
if exist(mat_file,'file') ~= 2
    error('ISYMREG:MissingStabilityReportData', ...
        'Report-only mode requires %s.',mat_file);
end
saved = load(mat_file,'benchmark');
required = {'schema_version','status','protocol','generated_at','runs', ...
    'details','aggregate','csv_file','mat_file','report_file'};
valid = isfield(saved,'benchmark') && isstruct(saved.benchmark) && ...
    isscalar(saved.benchmark) && all(isfield(saved.benchmark,required)) && ...
    saved.benchmark.schema_version == 1 && ...
    strcmp(saved.benchmark.status,'complete') && ...
    isstruct(saved.benchmark.protocol) && ...
    isscalar(saved.benchmark.protocol) && ...
    isequaln(saved.benchmark.protocol,protocol) && ...
    strcmp(saved.benchmark.protocol.sample_sha256,protocol.sample_sha256);
if ~valid
    error('ISYMREG:InvalidStabilityReportData', ...
        'The saved benchmark protocol does not match the requested protocol and sample hash.');
end
benchmark = saved.benchmark;
expected_run_count = 2*numel(protocol.seeds);
row_fields = {'arm','seed','sample_sha256','partition', ...
    'validation_count_used','test_count_used','selection_basis', ...
    'selection_validation_evaluations','selection_test_evaluations', ...
    'population_size','generations','configured_population_slots', ...
    'population_slots'};
valid_rows = isstruct(benchmark.runs) && ...
    numel(benchmark.runs) == expected_run_count && ...
    all(isfield(benchmark.runs,row_fields)) && ...
    isstruct(benchmark.details) && ...
    numel(benchmark.details) == expected_run_count;
if valid_rows
    valid_rows = all(strcmp({benchmark.runs.sample_sha256}, ...
        protocol.sample_sha256)) && ...
        all(strcmp({benchmark.runs.partition},'Training only')) && ...
        all([benchmark.runs.validation_count_used] == 0) && ...
        all([benchmark.runs.test_count_used] == 0) && ...
        all(strcmp({benchmark.runs.selection_basis},'training')) && ...
        all([benchmark.runs.selection_validation_evaluations] == 0) && ...
        all([benchmark.runs.selection_test_evaluations] == 0) && ...
        all([benchmark.runs.population_size] == protocol.population_size) && ...
        all([benchmark.runs.generations] == protocol.generations) && ...
        all([benchmark.runs.configured_population_slots] == ...
        protocol.configured_population_slots) && ...
        all([benchmark.runs.population_slots] == ...
        protocol.configured_population_slots);
end
if ~valid_rows
    error('ISYMREG:InvalidStabilityReportData', ...
        'The saved benchmark rows do not satisfy the protocol, sample hash, isolation, or budget rules.');
end
for seed_index = 1:numel(protocol.seeds)
    seed = protocol.seeds(seed_index);
    baseline_count = sum(strcmp({benchmark.runs.arm},'baseline') & ...
        [benchmark.runs.seed] == seed);
    recovery_count = sum(strcmp({benchmark.runs.arm},'recovery') & ...
        [benchmark.runs.seed] == seed);
    if baseline_count ~= 1 || recovery_count ~= 1
        error('ISYMREG:InvalidStabilityReportData', ...
            'The saved benchmark must contain one baseline and one recovery row for seed %d.',seed);
    end
end
benchmark.aggregate = build_aggregate(benchmark.runs,protocol);
benchmark.report_file = report_file;
write_report(report_file,benchmark,sample);

end

function checkpoint = build_checkpoint(protocol,rows,details,completed)

checkpoint.schema_version = 1;
checkpoint.protocol_id = protocol.protocol_id;
checkpoint.sample_sha256 = protocol.sample_sha256;
checkpoint.seeds = protocol.seeds;
checkpoint.population_size = protocol.population_size;
checkpoint.generations = protocol.generations;
checkpoint.recovery_settings = protocol.recovery_settings;
checkpoint.baseline_reproduction_reward_weight = ...
    protocol.baseline_reproduction_reward_weight;
checkpoint.recovery_reproduction_reward_weight = ...
    protocol.recovery_reproduction_reward_weight;
checkpoint.rows = rows;
checkpoint.details = details;
checkpoint.completed = completed;

end

function validate_checkpoint(checkpoint,protocol,run_count)

required = {'schema_version','protocol_id','sample_sha256','seeds', ...
    'population_size','generations','recovery_settings', ...
    'baseline_reproduction_reward_weight', ...
    'recovery_reproduction_reward_weight','rows','details','completed'};
valid = isstruct(checkpoint) && isscalar(checkpoint) && ...
    all(isfield(checkpoint,required)) && checkpoint.schema_version == 1 && ...
    strcmp(checkpoint.protocol_id,protocol.protocol_id) && ...
    strcmp(checkpoint.sample_sha256,protocol.sample_sha256) && ...
    isequal(checkpoint.seeds,protocol.seeds) && ...
    checkpoint.population_size == protocol.population_size && ...
    checkpoint.generations == protocol.generations && ...
    isequaln(checkpoint.recovery_settings,protocol.recovery_settings) && ...
    checkpoint.baseline_reproduction_reward_weight == ...
    protocol.baseline_reproduction_reward_weight && ...
    checkpoint.recovery_reproduction_reward_weight == ...
    protocol.recovery_reproduction_reward_weight && ...
    numel(checkpoint.rows) == run_count && ...
    numel(checkpoint.details) == run_count && ...
    numel(checkpoint.completed) == run_count;
if ~valid
    error('ISYMREG:InvalidStabilityCheckpoint', ...
        'The stability checkpoint does not match the requested protocol.');
end

end

function [rows,details,completed] = load_baseline_reference( ...
        file_name,protocol,rows,details,completed,arms)

if isstring(file_name) && isscalar(file_name)
    file_name = char(file_name);
end
if ~ischar(file_name) || exist(file_name,'file') ~= 2
    error('ISYMREG:InvalidStabilityBaseline', ...
        'The baseline reference must be an existing MAT file.');
end
saved = load(file_name,'benchmark');
if ~isfield(saved,'benchmark') || ...
        ~isstruct(saved.benchmark) || ~isscalar(saved.benchmark) || ...
        ~isfield(saved.benchmark,'protocol') || ...
        ~isfield(saved.benchmark,'runs') || ...
        ~isfield(saved.benchmark,'details')
    error('ISYMREG:InvalidStabilityBaseline', ...
        'The baseline reference does not contain a complete benchmark.');
end
reference = saved.benchmark;
compatible = strcmp(reference.protocol.sample_sha256,protocol.sample_sha256) && ...
    isequal(reference.protocol.seeds,protocol.seeds) && ...
    reference.protocol.population_size == protocol.population_size && ...
    reference.protocol.generations == protocol.generations && ...
    reference.protocol.baseline_reproduction_reward_weight == ...
    protocol.baseline_reproduction_reward_weight;
if ~compatible
    error('ISYMREG:InvalidStabilityBaseline', ...
        'The baseline reference uses a different dataset or search budget.');
end
for seed_index = 1:numel(protocol.seeds)
    source_index = find(strcmp({reference.runs.arm},'baseline') & ...
        [reference.runs.seed] == protocol.seeds(seed_index),1);
    if isempty(source_index)
        error('ISYMREG:InvalidStabilityBaseline', ...
            'The baseline reference is missing seed %d.', ...
            protocol.seeds(seed_index));
    end
    destination_index = (seed_index-1)*numel(arms)+1;
    rows(destination_index) = reference.runs(source_index);
    detail_index = find(strcmp({reference.details.arm},'baseline') & ...
        [reference.details.seed] == protocol.seeds(seed_index),1);
    if isempty(detail_index)
        error('ISYMREG:InvalidStabilityBaseline', ...
            'The baseline detail is missing seed %d.', ...
            protocol.seeds(seed_index));
    end
    details(destination_index) = reference.details(detail_index);
    completed(destination_index) = true;
end

end

function value = option_value(options,name,default_value)

value = default_value;
if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
end

end

function profile = normalize_profile(profile)

if isstring(profile) && isscalar(profile)
    profile = char(profile);
end
if ~ischar(profile) || size(profile,1) ~= 1
    error('ISYMREG:InvalidStabilityProfile', ...
        'The stability-ablation profile must be formal or test.');
end
profile = lower(strtrim(profile));
if isempty(profile) || ismember(profile,{'default','full'})
    profile = 'formal';
end
if ~ismember(profile,{'formal','test'})
    error('ISYMREG:InvalidStabilityProfile', ...
        'The stability-ablation profile must be formal or test.');
end

end

function mode = normalize_intervention_mode(mode)

if isstring(mode) && isscalar(mode)
    mode = char(mode);
end
if ~ischar(mode) || size(mode,1) ~= 1
    error('ISYMREG:InvalidStabilityIntervention', ...
        'The intervention_mode option must be bundle, reward_only, or recovery_only.');
end
mode = lower(strtrim(mode));
if ~ismember(mode,{'bundle','reward_only','recovery_only'})
    error('ISYMREG:InvalidStabilityIntervention', ...
        'The intervention_mode option must be bundle, reward_only, or recovery_only.');
end

end

function mode = intervention_mode(protocol)

if isfield(protocol,'intervention_mode')
    mode = protocol.intervention_mode;
else
    mode = 'bundle';
end

end

function enabled = intervention_recovery_enabled(protocol)

if isfield(protocol,'intervention_recovery_enabled')
    enabled = protocol.intervention_recovery_enabled;
else
    enabled = true;
end

end

function label = intervention_label(protocol)

if isfield(protocol,'intervention_label')
    label = protocol.intervention_label;
else
    label = 'Recovery stability bundle';
end

end

function description = intervention_description(protocol)

if isfield(protocol,'intervention_description')
    description = protocol.intervention_description;
else
    description = ['diversity recovery enabled; reproduction survivor-reward ' ...
        'weight set to zero; component effects are not separately attributable'];
end

end

function protocol = build_protocol(repository_root,sample,profile,intervention_mode)

sample_file = fullfile(repository_root,'sample','isymreg_project_sample.mat');
reference = isymreg_project_sample_config( ...
    isymreg_defaults(),'CU','fair_budget');
protocol.schema_version = 1;
protocol.protocol_id = 'isymreg-training-stability-ablation-v2';
protocol.status = 'Measured';
protocol.profile = profile;
protocol.dataset = 'ISYMREG_PROJECT_SAMPLE';
protocol.response = 'CU';
protocol.sample_file = sample_file;
protocol.sample_sha256 = sha256_file(sample_file);
protocol.seeds = 20260814:20260818;
protocol.population_size = 100;
protocol.generations = 60;
protocol.training_count = numel(sample.indices.train);
protocol.excluded_validation_count = numel(sample.indices.validation);
protocol.excluded_test_count = numel(sample.indices.test);
protocol.feature_count = size(sample.feature_values,2);
protocol.scaler = 'training-max-absolute';
protocol.selection_policy = 'training-only global Hall of Fame';
protocol.operator_set = strjoin(reference.nodes.functions.name,';');
protocol.baseline_reproduction_reward_weight = 1;
protocol.recovery_reproduction_reward_weight = 0;
protocol.recovery_settings = reference.evolution.diversity_recovery;
protocol.recovery_settings.enable = true;
benchmark_folder = fullfile(repository_root,'Results','sample_benchmark');
protocol.output_folder = fullfile(benchmark_folder,'stability_ablation_v2');
if strcmp(intervention_mode,'reward_only')
    protocol.protocol_id = 'isymreg-training-stability-reward-only-v3';
    protocol.recovery_reproduction_reward_weight = 0;
    protocol.intervention_mode = intervention_mode;
    protocol.intervention_label = 'Reward suppression only';
    protocol.intervention_description = ...
        'diversity recovery disabled; reproduction survivor-reward weight set to zero';
    protocol.intervention_recovery_enabled = false;
    protocol.output_folder = fullfile(benchmark_folder, ...
        'stability_reward_only_v3');
elseif strcmp(intervention_mode,'recovery_only')
    protocol.protocol_id = 'isymreg-training-stability-recovery-only-v3';
    protocol.recovery_reproduction_reward_weight = 1;
    protocol.intervention_mode = intervention_mode;
    protocol.intervention_label = 'Diversity recovery only';
    protocol.intervention_description = ...
        'diversity recovery enabled; reproduction survivor-reward weight unchanged';
    protocol.intervention_recovery_enabled = true;
    protocol.output_folder = fullfile(benchmark_folder, ...
        'stability_recovery_only_v3');
end
if strcmp(profile,'test')
    protocol.protocol_id = [protocol.protocol_id '-test'];
    protocol.status = 'Diagnostic';
    protocol.population_size = 20;
    protocol.generations = 4;
    protocol.recovery_settings.stagnation_window = 1;
    protocol.recovery_settings.improvement_tolerance = 1e12;
    protocol.recovery_settings.minimum_unique_fraction = 1;
    protocol.recovery_settings.replacement_fraction = 0.25;
    protocol.recovery_settings.minimum_replacements = 2;
    protocol.recovery_settings.cooldown_generations = 10;
    protocol.recovery_settings.maximum_events = 1;
    protocol.recovery_settings.duplicate_attempts = 10;
    if strcmp(intervention_mode,'bundle')
        protocol.output_folder = fullfile(benchmark_folder, ...
            'stability_ablation_test');
    else
        protocol.output_folder = [protocol.output_folder '_test'];
    end
end
protocol.configured_population_slots = ...
    protocol.population_size*protocol.generations;

end

function isr = stability_configuration(isr,arm,protocol)

isr = isymreg_project_sample_config(isr,protocol.response,'fair_budget');
isr.runcontrol.pop_size = protocol.population_size;
isr.runcontrol.num_gen = protocol.generations;
isr.runcontrol.timeout = Inf;
isr.runcontrol.runs = 1;
isr.runcontrol.suppressConfig = true;
isr.runcontrol.parallel.enable = false;
isr.runcontrol.parallel.auto = false;
isr.runcontrol.verbose = 0;
isr.runcontrol.quiet = true;
isr.userdata.xval = zeros(0,size(isr.userdata.xtrain,2));
isr.userdata.yval = zeros(0,size(isr.userdata.ytrain,2));
isr.userdata.xtest = zeros(0,size(isr.userdata.xtrain,2));
isr.userdata.ytest = zeros(0,size(isr.userdata.ytrain,2));
isr.userdata.raw_data = zeros(0,0);
isr.userdata.split.ratios = [1 0 0];
isr.userdata.split.indices.train = ...
    (1:size(isr.userdata.xtrain,1))';
isr.userdata.split.indices.validation = zeros(0,1);
isr.userdata.split.indices.test = zeros(0,1);
isr.userdata.user_fcn = @stability_audit_callback;
isr.userdata.stability_ablation_arm = arm;
isr.evolution.diversity_recovery = protocol.recovery_settings;
isr.evolution.diversity_recovery.enable = strcmp(arm,'recovery') && ...
    intervention_recovery_enabled(protocol);
if strcmp(arm,'recovery')
    isr.evolution.operator_adaptation.reproduction_reward_weight = ...
        protocol.recovery_reproduction_reward_weight;
else
    isr.evolution.operator_adaptation.reproduction_reward_weight = ...
        protocol.baseline_reproduction_reward_weight;
end

end

function [stop,isr] = stability_audit_callback(isr)

stop = false;
generation = isr.state.count-1;
[unique_count,unique_fraction] = population_diversity(isr,generation);
reproduction_probability = isr.operators.directrepro.p_direct;
soft_limit = Inf;
if isfield(isr.state,'complexity_control') && ...
        isstruct(isr.state.complexity_control) && ...
        isfield(isr.state.complexity_control,'soft_limit')
    soft_limit = isr.state.complexity_control.soft_limit;
end
if ~isfield(isr.results,'stability_ablation_trace') || ...
        ~isstruct(isr.results.stability_ablation_trace)
    trace = empty_trace;
else
    trace = isr.results.stability_ablation_trace;
end
trace.generation(end+1,1) = generation;
trace.unique_count(end+1,1) = unique_count;
trace.unique_fraction(end+1,1) = unique_fraction;
trace.reproduction_probability(end+1,1) = reproduction_probability;
trace.soft_limit(end+1,1) = soft_limit;
isr.results.stability_ablation_trace = trace;

end

function [unique_count,unique_fraction] = population_diversity(isr,generation)

population_size = numel(isr.pop);
reuse_core_monitor = isfield(isr.evolution,'diversity_recovery') && ...
    isr.evolution.diversity_recovery.enable && ...
    isfield(isr.state,'diversity_recovery') && ...
    isstruct(isr.state.diversity_recovery) && ...
    isfield(isr.state.diversity_recovery,'generation') && ...
    isr.state.diversity_recovery.generation == generation && ...
    isfield(isr.state.diversity_recovery,'unique_count');
if reuse_core_monitor
    unique_count = isr.state.diversity_recovery.unique_count;
    unique_fraction = unique_count/population_size;
    return;
end
[unique_count,unique_fraction] = ...
    isymreg_population_structural_diversity(isr,isr.pop);

end

function trace = empty_trace

trace = struct('generation',zeros(0,1), ...
    'unique_count',zeros(0,1),'unique_fraction',zeros(0,1), ...
    'reproduction_probability',zeros(0,1), ...
    'soft_limit',zeros(0,1));

end

function validate_training_only_run(isr,protocol,arm,seed)

if size(isr.userdata.xtrain,1) ~= protocol.training_count || ...
        size(isr.userdata.ytrain,1) ~= protocol.training_count
    error('ISYMREG:StabilityDataLeakage', ...
        '%s seed %d did not retain the canonical training-row count.', ...
        arm,seed);
end
excluded_fields = {'xval','yval','xtest','ytest','raw_data'};
for field_index = 1:numel(excluded_fields)
    name = excluded_fields{field_index};
    if ~isfield(isr.userdata,name) || ~isempty(isr.userdata.(name))
        error('ISYMREG:StabilityDataLeakage', ...
            '%s seed %d retained nonempty %s data.',arm,seed,name);
    end
end
selection_fields = {'basis','locked','test_used_for_selection', ...
    'validation_evaluation_count','test_evaluation_count'};
selection_valid = isfield(isr.results,'selection') && ...
    isstruct(isr.results.selection) && isscalar(isr.results.selection) && ...
    all(isfield(isr.results.selection,selection_fields));
if selection_valid
    selection = isr.results.selection;
    selection_valid = strcmp(selection.basis,'training') && ...
        isequal(selection.locked,true) && ...
        isequal(selection.test_used_for_selection,false) && ...
        selection.validation_evaluation_count == 0 && ...
        selection.test_evaluation_count == 0;
end
if ~selection_valid || isfield(isr.results,'valbest') || ...
        isfield(isr.results,'testbest')
    error('ISYMREG:StabilityDataLeakage', ...
        '%s seed %d did not complete training-only selection.',arm,seed);
end
if ~isfield(isr.results,'test_audit') || ...
        isr.results.test_audit.evaluation_count ~= 0
    error('ISYMREG:StabilityDataLeakage', ...
        '%s seed %d evaluated a test partition.',arm,seed);
end
evaluations = isr.results.search_evaluations;
if evaluations.population_slots ~= protocol.configured_population_slots || ...
        evaluations.generations ~= protocol.generations || ...
        evaluations.fitness_calls+evaluations.fitness_cache_hits ~= ...
        protocol.configured_population_slots
    error('ISYMREG:StabilityBudgetMismatch', ...
        '%s seed %d did not use the configured population-slot budget.', ...
        arm,seed);
end

end

function validate_paired_budget(pair,protocol,seed)

fields = {'population_slots','generations','population_size'};
for field_index = 1:numel(fields)
    name = fields{field_index};
    if pair(1).(name) ~= pair(2).(name)
        error('ISYMREG:StabilityBudgetMismatch', ...
            'Seed %d has unequal %s values across the two arms.',seed,name);
    end
end
if pair(1).population_slots ~= protocol.configured_population_slots
    error('ISYMREG:StabilityBudgetMismatch', ...
        'Seed %d did not use the canonical configured budget.',seed);
end

end

function [row,detail] = build_run_result(isr,protocol,arm,seed,runtime_seconds)

best_model = isymreg_model_to_struct(isr,'best',false,false,true);
selected_model = isymreg_model_to_struct(isr,'selected',false,false,true);
if ~best_model.valid || ~selected_model.valid
    error('ISYMREG:InvalidStabilityModel', ...
        '%s seed %d did not produce valid training models.',arm,seed);
end
best_original_rmse = original_training_rmse(isr,best_model);
selected_original_rmse = original_training_rmse(isr,selected_model);
trace = isr.results.stability_ablation_trace;
evaluations = isr.results.search_evaluations;
hall_of_fame = isr.results.hall_of_fame;
[event_count,applied_replacements] = recovery_counts(isr);
[active_gene_mask,active_gene_support] = active_genes(selected_model);
gene_structure = reshape(selected_model.genes.evaluation_strings,1,[]);
active_structure = gene_structure(active_gene_mask);
[structural_signature,canonical_structure] = ...
    isymreg_structural_signature(isr,selected_model.genes.geneStrs);

row = empty_run_row;
row.protocol_id = protocol.protocol_id;
row.schema_version = protocol.schema_version;
row.status = protocol.status;
row.profile = protocol.profile;
row.arm = arm;
row.recovery_enabled = isr.evolution.diversity_recovery.enable;
row.reproduction_reward_weight = ...
    isr.evolution.operator_adaptation.reproduction_reward_weight;
row.dataset = protocol.dataset;
row.response = protocol.response;
row.partition = 'Training only';
row.sample_sha256 = protocol.sample_sha256;
row.seed = seed;
row.training_count = protocol.training_count;
row.validation_count_used = 0;
row.test_count_used = 0;
row.population_size = protocol.population_size;
row.generations = protocol.generations;
row.configured_population_slots = protocol.configured_population_slots;
row.population_slots = evaluations.population_slots;
row.fitness_calls = evaluations.fitness_calls;
row.fitness_cache_hits = evaluations.fitness_cache_hits;
row.search_seconds = isr.state.runTimeElapsed;
row.runtime_seconds = runtime_seconds;
row.training_best_model_scale_rmse = best_model.train.rmse;
row.training_best_original_rmse = best_original_rmse;
row.selected_model_scale_rmse = selected_model.train.rmse;
row.selected_original_rmse = selected_original_rmse;
row.selection_basis = isr.results.selection.basis;
row.selection_validation_evaluations = ...
    isr.results.selection.validation_evaluation_count;
row.selection_test_evaluations = ...
    isr.results.selection.test_evaluation_count;
row.hof_unique = hall_of_fame.unique_seen;
row.hof_duplicates = hall_of_fame.duplicate_count;
row.hof_entries = numel(hall_of_fame.entries);
row.hof_total_seen = hall_of_fame.total_seen;
row.unique_fraction_final = trace.unique_fraction(end);
row.unique_fraction_minimum = min(trace.unique_fraction);
row.unique_fraction_auc = normalized_auc( ...
    trace.generation,trace.unique_fraction);
row.recovery_events = event_count;
row.recovery_applied = applied_replacements;
row.reproduction_probability_maximum = ...
    max(trace.reproduction_probability);
row.reproduction_probability_final = ...
    trace.reproduction_probability(end);
row.soft_limit_final = trace.soft_limit(end);
row.selected_complexity = selected_model.expComplexity;
row.selected_nodes = selected_model.numNodes;
row.selected_gene_count = selected_model.genes.num_genes;
row.selected_active_gene_count = sum(active_gene_mask);
row.selected_feature_count = numel(selected_model.inputs);
row.selected_feature_support = strjoin(selected_model.inputs,'; ');
row.selected_gene_support = strjoin(active_gene_support,'; ');
row.selected_structural_signature = structural_signature;
row.selected_gene_structure = strjoin(gene_structure,' | ');
row.selected_active_gene_structure = strjoin(active_structure,' | ');
row.selected_equation = model_equation(selected_model);

detail = empty_run_detail;
detail.arm = arm;
detail.seed = seed;
detail.trace = trace;
detail.selected_canonical_structure = canonical_structure;
detail.selected_genes = gene_structure;
detail.selected_active_gene_mask = active_gene_mask;
detail.selected_coefficients = selected_model.genes.geneWeights;
if isfield(isr.results,'diversity_recovery')
    detail.diversity_recovery = isr.results.diversity_recovery;
end
if isfield(isr.results,'operator_adaptation')
    detail.operator_adaptation = isr.results.operator_adaptation;
end
if isfield(isr.results,'complexity_control')
    detail.complexity_control = isr.results.complexity_control;
end

end

function rmse = original_training_rmse(isr,model)

response_column = isr.userdata.scaler.columns;
actual = isymreg_inverse_scaler( ...
    isr.userdata.ytrain,isr.userdata.scaler,response_column);
prediction = isymreg_inverse_scaler( ...
    model.train.ypred,isr.userdata.scaler,response_column);
metrics = isymreg_regression_metrics(actual,prediction);
rmse = metrics.rmse;

end

function [mask,support] = active_genes(model)

weights = model.genes.geneWeights;
if iscell(weights) && isscalar(weights)
    weights = weights{1};
end
gene_weights = weights(2:end,:);
tolerance = sqrt(eps)*max(1,norm(gene_weights(:),Inf));
mask = reshape(any(abs(gene_weights) > tolerance,2),1,[]);
indices = find(mask);
support = arrayfun(@(index) sprintf('g%d',index),indices, ...
    'UniformOutput',false);

end

function value = normalized_auc(generations,fractions)

generations = double(generations(:));
fractions = double(fractions(:));
if isempty(fractions)
    value = NaN;
elseif numel(fractions) == 1 || generations(end) == generations(1)
    value = fractions(end);
else
    value = trapz(generations,fractions)/ ...
        (generations(end)-generations(1));
end

end

function [events,applied] = recovery_counts(isr)

events = 0;
applied = 0;
if isfield(isr.state,'diversity_recovery') && ...
        isstruct(isr.state.diversity_recovery)
    state = isr.state.diversity_recovery;
    if isfield(state,'event_count')
        events = state.event_count;
    end
    if isfield(state,'applied_replacements')
        applied = state.applied_replacements;
    end
end

end

function equation = model_equation(model)

weights = model.genes.geneWeights;
if iscell(weights) && isscalar(weights)
    weights = weights{1};
end
weights = weights(:,1);
genes = model.genes.evaluation_strings;
parts = cell(1,numel(genes)+1);
parts{1} = sprintf('%.16g',weights(1));
for gene_index = 1:numel(genes)
    parts{gene_index+1} = sprintf('%+.16g*(%s)', ...
        weights(gene_index+1),genes{gene_index});
end
equation = strjoin(parts,' ');

end

function row = empty_run_row

row = struct('protocol_id','','schema_version',1,'status','', ...
    'profile','','arm','','recovery_enabled',false, ...
    'reproduction_reward_weight',NaN,'dataset','', ...
    'response','','partition','','sample_sha256','','seed',NaN, ...
    'training_count',NaN,'validation_count_used',0,'test_count_used',0, ...
    'population_size',NaN,'generations',NaN, ...
    'configured_population_slots',NaN,'population_slots',NaN, ...
    'fitness_calls',NaN,'fitness_cache_hits',NaN,'search_seconds',NaN, ...
    'runtime_seconds',NaN,'training_best_model_scale_rmse',NaN, ...
    'training_best_original_rmse',NaN,'selected_model_scale_rmse',NaN, ...
    'selected_original_rmse',NaN,'selection_basis','', ...
    'selection_validation_evaluations',NaN, ...
    'selection_test_evaluations',NaN,'hof_unique',NaN, ...
    'hof_duplicates',NaN,'hof_entries',NaN,'hof_total_seen',NaN, ...
    'unique_fraction_final',NaN,'unique_fraction_minimum',NaN, ...
    'unique_fraction_auc',NaN,'recovery_events',0, ...
    'recovery_applied',0,'reproduction_probability_maximum',NaN, ...
    'reproduction_probability_final',NaN,'soft_limit_final',NaN, ...
    'selected_complexity',NaN,'selected_nodes',NaN, ...
    'selected_gene_count',NaN,'selected_active_gene_count',NaN, ...
    'selected_feature_count',NaN,'selected_feature_support','', ...
    'selected_gene_support','','selected_structural_signature','', ...
    'selected_gene_structure','','selected_active_gene_structure','', ...
    'selected_equation','');

end

function detail = empty_run_detail

detail = struct('arm','','seed',NaN,'trace',empty_trace, ...
    'selected_canonical_structure','','selected_genes',{{}}, ...
    'selected_active_gene_mask',false(1,0),'selected_coefficients',[], ...
    'diversity_recovery',struct,'operator_adaptation',struct, ...
    'complexity_control',struct);

end

function aggregate = build_aggregate(rows,protocol)

baseline = rows(strcmp({rows.arm},'baseline'));
recovery = rows(strcmp({rows.arm},'recovery'));
[baseline,recovery] = align_pairs(baseline,recovery,protocol.seeds);
aggregate.baseline = aggregate_arm(baseline);
aggregate.recovery = aggregate_arm(recovery);
aggregate.paired.seed = reshape(protocol.seeds,[],1);
baseline_original_rmse = column(baseline,'training_best_original_rmse');
recovery_original_rmse = column(recovery,'training_best_original_rmse');
aggregate.paired.training_best_model_scale_rmse_delta = ...
    column(recovery,'training_best_model_scale_rmse')- ...
    column(baseline,'training_best_model_scale_rmse');
aggregate.paired.training_best_original_rmse_delta = ...
    recovery_original_rmse-baseline_original_rmse;
aggregate.paired.runtime_seconds_delta = ...
    column(recovery,'runtime_seconds')-column(baseline,'runtime_seconds');
aggregate.paired.unique_fraction_auc_delta = ...
    column(recovery,'unique_fraction_auc')- ...
    column(baseline,'unique_fraction_auc');
tie_tolerance = max(1e-12,sqrt(eps).*max( ...
    [ones(size(baseline_original_rmse)) abs(baseline_original_rmse) ...
    abs(recovery_original_rmse)],[],2));
aggregate.paired.tie_tolerance = tie_tolerance;
aggregate.paired.recovery_win_count = sum( ...
    aggregate.paired.training_best_original_rmse_delta < -tie_tolerance);
aggregate.paired.tie_count = sum( ...
    abs(aggregate.paired.training_best_original_rmse_delta) <= tie_tolerance);
aggregate.paired.baseline_win_count = sum( ...
    aggregate.paired.training_best_original_rmse_delta > tie_tolerance);
aggregate.paired.median_original_rmse_delta = median( ...
    aggregate.paired.training_best_original_rmse_delta);
aggregate.paired.worst_seed_original_rmse_delta = ...
    max(recovery_original_rmse)-max(baseline_original_rmse);
aggregate.paired.median_original_rmse_relative_change = relative_change( ...
    aggregate.recovery.training_best_original_rmse_median, ...
    aggregate.baseline.training_best_original_rmse_median);
aggregate.paired.worst_original_rmse_relative_improvement = ...
    relative_improvement( ...
    aggregate.recovery.training_best_original_rmse_worst, ...
    aggregate.baseline.training_best_original_rmse_worst);
aggregate.paired.median_runtime_relative_overhead = relative_change( ...
    aggregate.recovery.runtime_seconds_median, ...
    aggregate.baseline.runtime_seconds_median);
aggregate.acceptance = build_acceptance(aggregate.paired);
if ~strcmp(intervention_mode(protocol),'bundle')
    aggregate.acceptance.status = 'DIAGNOSTIC';
    aggregate.acceptance.overall_pass = false;
end

end

function acceptance = build_acceptance(paired)

acceptance.thresholds.worst_relative_improvement_minimum = 0.50;
acceptance.thresholds.median_relative_change_maximum = 0.05;
acceptance.thresholds.runtime_relative_overhead_maximum = 0.10;
acceptance.observed.worst_relative_improvement = ...
    paired.worst_original_rmse_relative_improvement;
acceptance.observed.median_relative_change = ...
    paired.median_original_rmse_relative_change;
acceptance.observed.runtime_relative_overhead = ...
    paired.median_runtime_relative_overhead;
acceptance.worst_improvement_pass = ...
    isfinite(acceptance.observed.worst_relative_improvement) && ...
    acceptance.observed.worst_relative_improvement >= ...
    acceptance.thresholds.worst_relative_improvement_minimum;
acceptance.median_change_pass = ...
    isfinite(acceptance.observed.median_relative_change) && ...
    acceptance.observed.median_relative_change <= ...
    acceptance.thresholds.median_relative_change_maximum;
acceptance.runtime_overhead_pass = ...
    isfinite(acceptance.observed.runtime_relative_overhead) && ...
    acceptance.observed.runtime_relative_overhead <= ...
    acceptance.thresholds.runtime_relative_overhead_maximum;
acceptance.overall_pass = acceptance.worst_improvement_pass && ...
    acceptance.median_change_pass && acceptance.runtime_overhead_pass;
if acceptance.overall_pass
    acceptance.status = 'PASS';
else
    acceptance.status = 'FAIL';
end

end

function value = relative_change(candidate,reference)

if reference > 0
    value = (candidate-reference)/reference;
elseif candidate == reference
    value = 0;
else
    value = Inf;
end

end

function value = relative_improvement(candidate,reference)

if reference > 0
    value = (reference-candidate)/reference;
elseif candidate == reference
    value = 0;
else
    value = -Inf;
end

end

function [baseline,recovery] = align_pairs(baseline,recovery,seeds)

ordered_baseline = repmat(empty_run_row,numel(seeds),1);
ordered_recovery = repmat(empty_run_row,numel(seeds),1);
for seed_index = 1:numel(seeds)
    baseline_index = find([baseline.seed] == seeds(seed_index),1);
    recovery_index = find([recovery.seed] == seeds(seed_index),1);
    if isempty(baseline_index) || isempty(recovery_index)
        error('ISYMREG:IncompleteStabilityPairs', ...
            'Seed %d does not have both ablation arms.',seeds(seed_index));
    end
    ordered_baseline(seed_index) = baseline(baseline_index);
    ordered_recovery(seed_index) = recovery(recovery_index);
end
baseline = ordered_baseline;
recovery = ordered_recovery;

end

function value = aggregate_arm(rows)

value.run_count = numel(rows);
value.training_best_model_scale_rmse_median = median( ...
    column(rows,'training_best_model_scale_rmse'));
value.training_best_model_scale_rmse_worst = max( ...
    column(rows,'training_best_model_scale_rmse'));
value.training_best_original_rmse_median = median( ...
    column(rows,'training_best_original_rmse'));
value.training_best_original_rmse_worst = max( ...
    column(rows,'training_best_original_rmse'));
value.runtime_seconds_median = median(column(rows,'runtime_seconds'));
value.fitness_calls_median = median(column(rows,'fitness_calls'));
value.fitness_cache_hits_median = median(column(rows,'fitness_cache_hits'));
value.hof_unique_median = median(column(rows,'hof_unique'));
value.hof_duplicates_median = median(column(rows,'hof_duplicates'));
value.unique_fraction_final_median = median( ...
    column(rows,'unique_fraction_final'));
value.unique_fraction_minimum_median = median( ...
    column(rows,'unique_fraction_minimum'));
value.unique_fraction_auc_median = median( ...
    column(rows,'unique_fraction_auc'));
value.recovery_events_total = sum(column(rows,'recovery_events'));
value.recovery_applied_total = sum(column(rows,'recovery_applied'));
value.reproduction_probability_maximum = max( ...
    column(rows,'reproduction_probability_maximum'));
value.reproduction_probability_final_median = median( ...
    column(rows,'reproduction_probability_final'));
value.soft_limit_final_median = finite_median( ...
    column(rows,'soft_limit_final'));

end

function values = column(rows,name)

values = reshape([rows.(name)],[],1);

end

function value = finite_median(values)

values = values(isfinite(values));
if isempty(values)
    value = Inf;
else
    value = median(values);
end

end

function write_report(report_file,benchmark,sample)

fid = fopen(report_file,'w','n','UTF-8');
if fid == -1
    error('ISYMREG:StabilityReportWriteFailed', ...
        'Could not write %s.',report_file);
end
cleanup = onCleanup(@() close_file(fid));
protocol = benchmark.protocol;
acceptance = benchmark.aggregate.acceptance;
mode = intervention_mode(protocol);
intervention_name = intervention_label(protocol);
intervention_text = intervention_description(protocol);
baseline = benchmark.runs(strcmp({benchmark.runs.arm},'baseline'));
recovery = benchmark.runs(strcmp({benchmark.runs.arm},'recovery'));
[baseline,recovery] = align_pairs(baseline,recovery,protocol.seeds);

fprintf(fid,'%s\n','<!doctype html><html lang="en"><head><meta charset="utf-8">');
fprintf(fid,'%s\n','<meta name="viewport" content="width=device-width,initial-scale=1">');
fprintf(fid,'%s\n','<title>ISYMREG Training-Only Stability Ablation</title>');
fprintf(fid,'%s\n',['<style>*{box-sizing:border-box;color:#000}body{font-family:Arial,Helvetica,sans-serif;background:#eef1f3;margin:0}' ...
    'main{max-width:1320px;margin:24px auto;background:#fff;border:1px solid #777;padding:36px}' ...
    'h1{margin:0 0 8px;font-size:30px}h2{margin-top:34px;border-bottom:2px solid #000;padding-bottom:7px}' ...
    'p,li{line-height:1.52}.meta{margin-top:0}.note{border-left:5px solid #000;background:#f2f2f2;padding:13px 16px}' ...
    '.kpis{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin:18px 0}' ...
    '.kpi{border:1px solid #777;padding:14px;background:#fafafa}.kpi span{display:block;font-size:12px;text-transform:uppercase}' ...
    '.kpi strong{display:block;font-size:22px;margin-top:6px;font-variant-numeric:tabular-nums}' ...
    '.scroll{overflow-x:auto}table{width:100%;border-collapse:collapse;margin:14px 0 26px;font-variant-numeric:tabular-nums}' ...
    'th,td{border:1px solid #777;padding:8px;text-align:left;vertical-align:top}th{background:#e6e6e6}' ...
    'code{font-family:Arial,Helvetica,sans-serif;white-space:pre-wrap;overflow-wrap:anywhere}' ...
    'a{text-decoration:underline}figure{margin:18px 0 28px;border:1px solid #777;padding:14px;background:#fff}' ...
    'figcaption{font-size:13px;line-height:1.45;margin-top:10px}.small{font-size:12px}' ...
    '@media(max-width:850px){main{margin:0;padding:20px}.kpis{grid-template-columns:1fr 1fr}}' ...
    '@media print{body{background:#fff}main{border:0;margin:0;max-width:none}}</style></head><body><main>']);
fprintf(fid,'<h1>ISYMREG Training-Only Stability Ablation</h1>');
fprintf(fid,'<p class="meta">Protocol <strong>%s</strong> · %s · generated %s</p>', ...
    html_escape(protocol.protocol_id),html_escape(protocol.status), ...
    datestr(now,'dd-mmm-yyyy HH:MM:SS'));
fprintf(fid,['<p class="note"><strong>Isolation rule.</strong> Both arms use only the %d canonical CU training rows. ' ...
    'The %d validation rows, %d test rows, and raw-data matrix are explicitly empty during evolution and final selection. ' ...
    'Every completed run is rejected if validation or test evaluation counts are nonzero.</p>'], ...
    protocol.training_count,protocol.excluded_validation_count, ...
    protocol.excluded_test_count);
fprintf(fid,['<p class="note"><strong>Intervention definition.</strong> %s: %s. ' ...
    'The reproduction survivor-reward weight is %g in baseline and %g in the intervention arm.</p>'], ...
    html_escape(intervention_name),html_escape(intervention_text), ...
    protocol.baseline_reproduction_reward_weight, ...
    protocol.recovery_reproduction_reward_weight);
fprintf(fid,'<div class="kpis">');
write_kpi(fid,'Paired seeds',numel(protocol.seeds));
write_kpi(fid,'Budget per arm / seed',sprintf('%d slots',protocol.configured_population_slots));
write_kpi(fid,'Population × generations',sprintf('%d × %d',protocol.population_size,protocol.generations));
write_kpi(fid,'Acceptance decision',acceptance.status);
fprintf(fid,'</div>');
fprintf(fid,'<p><a href="ISYMREG_stability_ablation.csv">CSV data</a> · <a href="ISYMREG_stability_ablation.mat">MAT data and generation traces</a></p>');

fprintf(fid,'<h2>Protocol</h2><div class="scroll"><table><tbody>');
write_protocol_row(fid,'Dataset',protocol.dataset);
write_protocol_row(fid,'Response',protocol.response);
write_protocol_row(fid,'Sample SHA-256',protocol.sample_sha256);
write_protocol_row(fid,'Seeds',strjoin(arrayfun(@num2str,protocol.seeds,'UniformOutput',false),', '));
write_protocol_row(fid,'Numeric scaling',protocol.scaler);
write_protocol_row(fid,'Function set',protocol.operator_set);
write_protocol_row(fid,'Selection policy',protocol.selection_policy);
write_protocol_row(fid,'Intervention-arm interpretation',intervention_text);
write_protocol_row(fid,'Recovery trigger',sprintf( ...
    '%d stagnant generations and structural unique fraction <= %.3g', ...
    protocol.recovery_settings.stagnation_window, ...
    protocol.recovery_settings.minimum_unique_fraction));
write_protocol_row(fid,'Recovery injection',sprintf( ...
    'fresh fraction %.3g; incumbent feature-seeded fraction %.3g', ...
    protocol.recovery_settings.replacement_fraction, ...
    protocol.recovery_settings.feature_seed_fraction));
write_protocol_row(fid,'Reproduction survivor-reward weight', ...
    sprintf('baseline = %g; recovery = %g', ...
    protocol.baseline_reproduction_reward_weight, ...
    protocol.recovery_reproduction_reward_weight));
write_protocol_row(fid,'Feature space',sprintf('%d features; effective rank %d/%d; condition number %.4g', ...
    protocol.feature_count,sample.audit.effective_rank,protocol.feature_count, ...
    sample.audit.condition_number));
fprintf(fid,'</tbody></table></div>');

fprintf(fid,'<h2>Aggregate comparison</h2>');
fprintf(fid,'<p>RMSE is reported for the global training incumbent. The original-scale value is in CU response units. Worst means the largest RMSE across the five predefined seeds.</p>');
fprintf(fid,'<div class="scroll"><table><thead><tr><th>Arm</th><th>Median model RMSE</th><th>Worst model RMSE</th><th>Median raw RMSE</th><th>Worst raw RMSE</th><th>Median runtime</th><th>Median HOF unique / duplicates</th><th>Median final / minimum unique fraction</th><th>Median unique AUC</th><th>Recovery events / applied</th><th>Max / final reproduction probability</th><th>Median final soft limit</th></tr></thead><tbody>');
write_aggregate_row(fid,'Baseline',benchmark.aggregate.baseline);
write_aggregate_row(fid,intervention_name,benchmark.aggregate.recovery);
fprintf(fid,'</tbody></table></div>');
fprintf(fid,['<p class="note">Paired median raw-RMSE delta (recovery − baseline): <strong>%s</strong>. ' ...
    'Worst-seed raw-RMSE delta: <strong>%s</strong>. Median relative RMSE change: <strong>%s</strong>. ' ...
    'Worst relative RMSE improvement: <strong>%s</strong>. Relative change in median runtime: <strong>%s</strong>. ' ...
    'Wins / ties / losses for the intervention: <strong>%d / %d / %d</strong>.</p>'], ...
    format_number(benchmark.aggregate.paired.median_original_rmse_delta), ...
    format_number(benchmark.aggregate.paired.worst_seed_original_rmse_delta), ...
    format_percent(benchmark.aggregate.paired.median_original_rmse_relative_change), ...
    format_percent(benchmark.aggregate.paired.worst_original_rmse_relative_improvement), ...
    format_percent(benchmark.aggregate.paired.median_runtime_relative_overhead), ...
    benchmark.aggregate.paired.recovery_win_count, ...
    benchmark.aggregate.paired.tie_count, ...
    benchmark.aggregate.paired.baseline_win_count);

fprintf(fid,'<h2>Decision status</h2>');
if strcmp(mode,'bundle')
    fprintf(fid,['<p class="note"><strong>%s.</strong> All three predefined criteria must pass. ' ...
        'This decision applies to the combined stability intervention bundle.</p>'], ...
        html_escape(acceptance.status));
else
    fprintf(fid,['<p class="note"><strong>DIAGNOSTIC.</strong> This component arm is interpreted only inside ' ...
        'the pre-registered 2×2 factorial comparison; the deployment criteria below are descriptive and do not ' ...
        'constitute a separate accept/reject decision.</p>']);
end
fprintf(fid,'<div class="scroll"><table><thead><tr><th>Criterion</th><th>Observed</th><th>Requirement</th><th>Outcome</th></tr></thead><tbody>');
write_acceptance_row(fid,'Worst RMSE relative improvement', ...
    format_percent(acceptance.observed.worst_relative_improvement), ...
    '&ge; 50%',acceptance.worst_improvement_pass);
write_acceptance_row(fid,'Median RMSE relative change', ...
    format_percent(acceptance.observed.median_relative_change), ...
    '&le; 5%',acceptance.median_change_pass);
write_acceptance_row(fid,'Relative change in median runtime', ...
    format_percent(acceptance.observed.runtime_relative_overhead), ...
    '&le; 10%',acceptance.runtime_overhead_pass);
fprintf(fid,'</tbody></table></div>');

if strcmp(protocol.profile,'formal')
    write_comparison_figure(fid,baseline,recovery,protocol.seeds,intervention_name);
end

fprintf(fid,'<h2>Paired seed results</h2><div class="scroll"><table><thead><tr><th>Seed</th><th>Baseline raw RMSE</th><th>%s raw RMSE</th><th>RMSE delta</th><th>Baseline unique AUC</th><th>%s unique AUC</th><th>AUC delta</th><th>Baseline runtime</th><th>Intervention runtime</th><th>Recovery events / applied</th></tr></thead><tbody>', ...
    html_escape(intervention_name),html_escape(intervention_name));
for seed_index = 1:numel(protocol.seeds)
    delta_rmse = recovery(seed_index).training_best_original_rmse- ...
        baseline(seed_index).training_best_original_rmse;
    delta_auc = recovery(seed_index).unique_fraction_auc- ...
        baseline(seed_index).unique_fraction_auc;
    fprintf(fid,'<tr><td>%d</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s s</td><td>%s s</td><td>%d / %d</td></tr>', ...
        protocol.seeds(seed_index), ...
        format_number(baseline(seed_index).training_best_original_rmse), ...
        format_number(recovery(seed_index).training_best_original_rmse), ...
        format_number(delta_rmse), ...
        format_number(baseline(seed_index).unique_fraction_auc), ...
        format_number(recovery(seed_index).unique_fraction_auc), ...
        format_number(delta_auc), ...
        format_number(baseline(seed_index).runtime_seconds), ...
        format_number(recovery(seed_index).runtime_seconds), ...
        recovery(seed_index).recovery_events, ...
        recovery(seed_index).recovery_applied);
end
fprintf(fid,'</tbody></table></div>');

fprintf(fid,'<h2>Selected structures</h2>');
fprintf(fid,'<p>These models are selected from the global Hall of Fame using training fitness only. Feature support lists the inputs referenced by the selected genes; gene support lists nonzero linear gene terms.</p>');
fprintf(fid,'<div class="scroll"><table><thead><tr><th>Arm</th><th>Seed</th><th>Selected raw RMSE</th><th>Complexity / nodes</th><th>Active genes</th><th>Feature support</th><th>Gene structure</th><th>Equation</th><th>Structural signature</th></tr></thead><tbody>');
for row_index = 1:numel(benchmark.runs)
    row = benchmark.runs(row_index);
    fprintf(fid,'<tr><td>%s</td><td>%d</td><td>%s</td><td>%s / %s</td><td>%s</td><td>%s</td><td><code>%s</code></td><td><code>%s</code></td><td><code>%s</code></td></tr>', ...
        html_escape(row.arm),row.seed,format_number(row.selected_original_rmse), ...
        format_number(row.selected_complexity),format_number(row.selected_nodes), ...
        html_escape(row.selected_gene_support), ...
        html_escape(row.selected_feature_support), ...
        html_escape(row.selected_gene_structure), ...
        html_escape(row.selected_equation), ...
        html_escape(row.selected_structural_signature));
end
fprintf(fid,'</tbody></table></div>');

fprintf(fid,'<h2>Metric definitions</h2><ul>');
fprintf(fid,'<li><strong>Population slots</strong> are the fixed population size multiplied by completed generations; cache hits remain inside this same budget.</li>');
fprintf(fid,'<li><strong>HOF unique / duplicates</strong> are canonical structures retained or encountered as duplicates by the global Hall of Fame.</li>');
fprintf(fid,'<li><strong>Unique fraction AUC</strong> is the trapezoidal area of structural unique fraction over generation, divided by the observed generation span; it remains on a 0–1 scale.</li>');
fprintf(fid,'<li><strong>Recovery events / applied</strong> distinguish scheduled triggers from the number of fresh individuals actually inserted.</li>');
fprintf(fid,'<li><strong>Reproduction probability</strong> is sampled after each generation; the maximum and final values expose clone-amplifying operator drift.</li>');
fprintf(fid,'<li><strong>Wins, ties, and losses</strong> use a scale-aware numeric tolerance stored for every paired seed in the MAT export.</li>');
fprintf(fid,'</ul><p class="small">This ablation is a training-search stability diagnostic. It does not estimate generalisation performance because validation and test data are deliberately unavailable.</p>');
fprintf(fid,'%s\n','</main></body></html>');
fclose(fid);
clear cleanup

end

function write_comparison_figure(fid,baseline,recovery,seeds,intervention_name)

baseline_rmse = column(baseline,'training_best_original_rmse');
recovery_rmse = column(recovery,'training_best_original_rmse');
all_rmse = [baseline_rmse; recovery_rmse];
if isempty(all_rmse) || any(~isfinite(all_rmse)) || any(all_rmse < 0)
    error('ISYMREG:InvalidStabilityFigureData', ...
        'The stability comparison figure requires finite nonnegative RMSE values.');
end
canvas_width = 1180;
canvas_height = 520;
plot_left = 100;
plot_right = 1125;
plot_top = 88;
plot_bottom = 420;
plot_width = plot_right-plot_left;
plot_height = plot_bottom-plot_top;
if numel(seeds) == 1
    x_positions = plot_left+plot_width/2;
else
    x_positions = linspace(plot_left,plot_right,numel(seeds));
end
axis_maximum = max(all_rmse)*1.10;
if axis_maximum <= 0
    axis_maximum = 1;
end
baseline_y = plot_bottom-plot_height*(baseline_rmse/axis_maximum);
recovery_y = plot_bottom-plot_height*(recovery_rmse/axis_maximum);
baseline_points = svg_points(x_positions,baseline_y);
recovery_points = svg_points(x_positions,recovery_y);

fprintf(fid,'<h2>Baseline vs %s comparison</h2>',html_escape(intervention_name));
fprintf(fid,'%s',['<figure><svg viewBox="0 0 1180 520" width="100%" ' ...
    'role="img" aria-labelledby="stability-comparison-title stability-comparison-description" ' ...
    'style="display:block;font-family:Arial,Helvetica,sans-serif;background:#fff">']);
fprintf(fid,'%s',['<title id="stability-comparison-title">Training raw RMSE by paired seed</title>' ...
    '<desc id="stability-comparison-description">Solid black baseline and dashed gray intervention ' ...
    'training raw RMSE values for the five predefined paired seeds.</desc>']);
fprintf(fid,'<rect x="0.5" y="0.5" width="%g" height="%g" fill="#fff" stroke="#000"/>', ...
    canvas_width-1,canvas_height-1);
fprintf(fid,'<text x="%g" y="32" fill="#000" font-size="20" font-weight="700">Training raw RMSE across paired seeds</text>', ...
    plot_left);
fprintf(fid,'<line x1="760" y1="47" x2="810" y2="47" stroke="#000" stroke-width="2.5"/>');
fprintf(fid,'<circle cx="785" cy="47" r="5" fill="#fff" stroke="#000" stroke-width="2"/>');
fprintf(fid,'<text x="820" y="52" fill="#000" font-size="14">Baseline</text>');
fprintf(fid,'<line x1="955" y1="47" x2="1005" y2="47" stroke="#666" stroke-width="2.5" stroke-dasharray="9 6"/>');
fprintf(fid,'<circle cx="980" cy="47" r="5" fill="#777" stroke="#444" stroke-width="2"/>');
fprintf(fid,'<text x="1015" y="52" fill="#000" font-size="14">%s</text>', ...
    html_escape(intervention_name));
tick_count = 5;
for tick_index = 0:tick_count
    tick_fraction = tick_index/tick_count;
    tick_value = axis_maximum*tick_fraction;
    tick_y = plot_bottom-plot_height*tick_fraction;
    fprintf(fid,'<line x1="%g" y1="%.3f" x2="%g" y2="%.3f" stroke="#b3b3b3" stroke-width="1"/>', ...
        plot_left,tick_y,plot_right,tick_y);
    fprintf(fid,'<text x="%g" y="%.3f" fill="#000" font-size="13" text-anchor="end" dominant-baseline="middle">%s</text>', ...
        plot_left-13,tick_y,html_escape(format_number(tick_value)));
end
for seed_index = 1:numel(seeds)
    point_x = x_positions(seed_index);
    fprintf(fid,'<line x1="%.3f" y1="%.3f" x2="%.3f" y2="%.3f" stroke="#999" stroke-width="1.5"/>', ...
        point_x,baseline_y(seed_index),point_x,recovery_y(seed_index));
    fprintf(fid,'<line x1="%.3f" y1="%g" x2="%.3f" y2="%g" stroke="#000" stroke-width="1.5"/>', ...
        point_x,plot_bottom,point_x,plot_bottom+7);
    fprintf(fid,'<text x="%.3f" y="%g" fill="#000" font-size="13" text-anchor="middle">%d</text>', ...
        point_x,plot_bottom+27,seeds(seed_index));
end
fprintf(fid,'<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#000" stroke-width="2"/>', ...
    plot_left,plot_top,plot_left,plot_bottom);
fprintf(fid,'<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#000" stroke-width="2"/>', ...
    plot_left,plot_bottom,plot_right,plot_bottom);
fprintf(fid,'<polyline points="%s" fill="none" stroke="#000" stroke-width="2.5" stroke-linejoin="round"/>', ...
    baseline_points);
fprintf(fid,'<polyline points="%s" fill="none" stroke="#666" stroke-width="2.5" stroke-dasharray="9 6" stroke-linejoin="round"/>', ...
    recovery_points);
for seed_index = 1:numel(seeds)
    fprintf(fid,['<circle cx="%.3f" cy="%.3f" r="6" fill="#fff" stroke="#000" stroke-width="2">' ...
        '<title>Baseline seed %d: %s</title></circle>'], ...
        x_positions(seed_index),baseline_y(seed_index),seeds(seed_index), ...
        html_escape(format_number(baseline_rmse(seed_index))));
    fprintf(fid,['<circle cx="%.3f" cy="%.3f" r="6" fill="#777" stroke="#444" stroke-width="2">' ...
        '<title>%s seed %d: %s</title></circle>'], ...
        x_positions(seed_index),recovery_y(seed_index), ...
        html_escape(intervention_name),seeds(seed_index), ...
        html_escape(format_number(recovery_rmse(seed_index))));
end
fprintf(fid,'<text x="%g" y="488" fill="#000" font-size="15" font-weight="700" text-anchor="middle">Seed</text>', ...
    (plot_left+plot_right)/2);
fprintf(fid,'<text x="27" y="%g" fill="#000" font-size="15" font-weight="700" text-anchor="middle" transform="rotate(-90 27 %g)">Training raw RMSE (CU)</text>', ...
    (plot_top+plot_bottom)/2,(plot_top+plot_bottom)/2);
fprintf(fid,['</svg><figcaption>Fig. Stability comparison. Each vertical gray connector is one paired seed. ' ...
    'The solid black series is the baseline; the dashed gray series is %s. ' ...
    'Values are training-only original-scale RMSE and do not use validation or test observations.</figcaption></figure>'], ...
    html_escape(intervention_name));

end

function points = svg_points(x_values,y_values)

parts = arrayfun(@(x_value,y_value) sprintf('%.3f,%.3f', ...
    x_value,y_value),x_values(:),y_values(:),'UniformOutput',false);
points = strjoin(parts,' ');

end

function write_kpi(fid,label,value)

if isnumeric(value)
    value = num2str(value);
end
fprintf(fid,'<div class="kpi"><span>%s</span><strong>%s</strong></div>', ...
    html_escape(label),html_escape(value));

end

function write_protocol_row(fid,label,value)

fprintf(fid,'<tr><th>%s</th><td>%s</td></tr>', ...
    html_escape(label),html_escape(value));

end

function write_acceptance_row(fid,label,observed,requirement,passed)

fprintf(fid,'<tr><th>%s</th><td>%s</td><td>%s</td><td><strong>%s</strong></td></tr>', ...
    html_escape(label),html_escape(observed),requirement, ...
    acceptance_label(passed));

end

function write_aggregate_row(fid,label,value)

fprintf(fid,'<tr><th>%s</th><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s s</td><td>%s / %s</td><td>%s / %s</td><td>%s</td><td>%s / %s</td><td>%s / %s</td><td>%s</td></tr>', ...
    html_escape(label), ...
    format_number(value.training_best_model_scale_rmse_median), ...
    format_number(value.training_best_model_scale_rmse_worst), ...
    format_number(value.training_best_original_rmse_median), ...
    format_number(value.training_best_original_rmse_worst), ...
    format_number(value.runtime_seconds_median), ...
    format_number(value.hof_unique_median), ...
    format_number(value.hof_duplicates_median), ...
    format_number(value.unique_fraction_final_median), ...
    format_number(value.unique_fraction_minimum_median), ...
    format_number(value.unique_fraction_auc_median), ...
    format_number(value.recovery_events_total), ...
    format_number(value.recovery_applied_total), ...
    format_number(value.reproduction_probability_maximum), ...
    format_number(value.reproduction_probability_final_median), ...
    format_number(value.soft_limit_final_median));

end

function value = acceptance_label(passed)

if passed
    value = 'PASS';
else
    value = 'FAIL';
end

end

function value = format_percent(number)

if ~isnumeric(number) || ~isscalar(number) || isnan(number)
    value = 'N/A';
elseif isinf(number) && number > 0
    value = 'Inf%';
elseif isinf(number)
    value = '-Inf%';
else
    value = sprintf('%.3f%%',100*number);
end

end

function value = format_number(number)

if ~isnumeric(number) || ~isscalar(number) || isnan(number)
    value = 'N/A';
elseif isinf(number)
    value = 'Inf';
elseif number == 0
    value = '0';
elseif abs(number) >= 1e5 || abs(number) < 1e-4
    value = sprintf('%.5e',number);
else
    value = sprintf('%.7g',number);
end

end

function value = html_escape(value)

if isstring(value) && isscalar(value)
    value = char(value);
elseif isnumeric(value) && isscalar(value)
    value = num2str(value);
elseif ~ischar(value)
    value = '';
end
value = strrep(value,'&','&amp;');
value = strrep(value,'<','&lt;');
value = strrep(value,'>','&gt;');
value = strrep(value,'"','&quot;');
value = strrep(value,'''','&#39;');

end

function digest = sha256_file(file_name)

fid = fopen(file_name,'rb');
if fid == -1
    error('ISYMREG:StabilitySampleHashFailed', ...
        'Could not open %s.',file_name);
end
cleanup = onCleanup(@() close_file(fid));
bytes = fread(fid,Inf,'*uint8');
fclose(fid);
clear cleanup
try
    engine = java.security.MessageDigest.getInstance('SHA-256');
    engine.update(uint8(bytes(:)));
    raw_digest = typecast(engine.digest(),'uint8');
    digest = lower(reshape(dec2hex(raw_digest,2).',1,[]));
catch exception
    error('ISYMREG:StabilitySampleHashFailed', ...
        'SHA-256 computation failed: %s',exception.message);
end

end

function close_file(fid)

if isnumeric(fid) && isscalar(fid) && fid >= 0
    open_files = fopen('all');
    if any(open_files == fid)
        fclose(fid);
    end
end

end
