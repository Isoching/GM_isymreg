function benchmark = run_isymreg_pysr_wallclock_benchmark(options)

if nargin < 1 || isempty(options)
    options = struct;
end
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));
sample = isymreg_load_project_sample();
response_name = upper(option_value(options,'response','CU'));
wall_time_seconds = option_value(options,'wall_time_seconds',60);
seeds = reshape(option_value(options,'seeds',20260814:20260818),1,[]);
diagnostic = logical(option_value(options,'diagnostic',false));
maximum_new_runs = option_value(options,'maximum_new_runs',Inf);
output_folder = option_value(options,'output_folder', ...
    fullfile(repository_root,'Results','sample_benchmark'));
validate_protocol_options(response_name,wall_time_seconds,seeds,diagnostic,sample.seed);
validateattributes(maximum_new_runs,{'numeric'}, ...
    {'scalar','real','positive'});
if exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end

sample_file = fullfile(repository_root,'sample','isymreg_project_sample.mat');
sample_sha256 = sha256_file(sample_file);
protocol_id = 'isymreg-pysr-wallclock-v1';
status = 'Measured';
if diagnostic
    protocol_id = [protocol_id '-diagnostic'];
    status = 'Diagnostic';
end
protocol = build_protocol(protocol_id,status,response_name,wall_time_seconds, ...
    seeds,sample,sample_sha256);
pysr_rows = load_pysr_rows(output_folder,protocol);

isymreg_rows = repmat(empty_run_row,1,numel(seeds));
completed = false(1,numel(seeds));
checkpoint_file = fullfile(output_folder,'ISYMREG_wallclock_checkpoint.mat');
if exist(checkpoint_file,'file') == 2
    saved = load(checkpoint_file,'checkpoint');
    validate_checkpoint(saved.checkpoint,protocol);
    isymreg_rows = saved.checkpoint.rows;
    completed = saved.checkpoint.completed;
end
new_run_count = 0;
for seed_index = 1:numel(seeds)
    if completed(seed_index)
        continue;
    end
    seed = seeds(seed_index);
    configuration = @(isr) wall_clock_configuration( ...
        isr,response_name,wall_time_seconds);
    total_timer = tic;
    isr = isymreg_run(configuration,seed);
    total_seconds = toc(total_timer);
    model = isymreg_model_to_struct(isr,'selected',false,false,true);
    if ~model.valid
        error('ISYMREG:WallClockModelInvalid', ...
            'The selected wall-clock model is invalid for seed %d.',seed);
    end
    isymreg_rows(seed_index) = build_isymreg_row( ...
        isr,model,protocol,seed,total_seconds);
    fprintf('ISYMREG wall-clock search %d/%d seed=%d evaluations=%.0f seconds=%.3f\n', ...
        seed_index,numel(seeds),seed, ...
        isymreg_rows(seed_index).actual_search_evaluations, ...
        isymreg_rows(seed_index).search_seconds);
    completed(seed_index) = true;
    checkpoint.protocol_id = protocol.protocol_id;
    checkpoint.sample_sha256 = protocol.sample_sha256;
    checkpoint.seeds = protocol.seeds;
    checkpoint.wall_time_seconds = protocol.wall_time_seconds;
    checkpoint.rows = isymreg_rows;
    checkpoint.completed = completed;
    save(checkpoint_file,'checkpoint','-v7.3');
    new_run_count = new_run_count+1;
    if new_run_count >= maximum_new_runs
        break;
    end
end
if ~all(completed)
    benchmark.schema_version = 1;
    benchmark.status = 'partial';
    benchmark.protocol = protocol;
    benchmark.isymreg_runs = isymreg_rows;
    benchmark.completed = completed;
    benchmark.checkpoint_file = checkpoint_file;
    return;
end

aggregate = build_aggregate(isymreg_rows,pysr_rows,seeds);
combined_table = build_combined_table(isymreg_rows,pysr_rows);
aggregate_table = build_aggregate_table(aggregate);
combined_file = fullfile(output_folder,'ISYMREG_PySR_wallclock_runs.csv');
aggregate_file = fullfile(output_folder,'ISYMREG_PySR_wallclock_aggregate.csv');
writetable(combined_table,combined_file);
writetable(aggregate_table,aggregate_file);
report_file = fullfile(output_folder,'ISYMREG_PySR_wallclock_comparison.html');
write_report(report_file,protocol,isymreg_rows,pysr_rows,aggregate,sample);

benchmark.schema_version = 1;
benchmark.protocol = protocol;
benchmark.isymreg_runs = isymreg_rows;
benchmark.pysr_runs = pysr_rows;
benchmark.aggregate = aggregate;
benchmark.combined_csv = combined_file;
benchmark.aggregate_csv = aggregate_file;
benchmark.report_file = report_file;
save(fullfile(output_folder,'ISYMREG_PySR_wallclock_benchmark.mat'), ...
    'benchmark','-v7.3');
if exist(checkpoint_file,'file') == 2
    delete(checkpoint_file);
end

end

function validate_checkpoint(checkpoint,protocol)

required = {'protocol_id','sample_sha256','seeds','wall_time_seconds', ...
    'rows','completed'};
if ~isstruct(checkpoint) || ~isscalar(checkpoint) || ...
        ~all(isfield(checkpoint,required)) || ...
        ~strcmp(checkpoint.protocol_id,protocol.protocol_id) || ...
        ~strcmp(checkpoint.sample_sha256,protocol.sample_sha256) || ...
        ~isequal(checkpoint.seeds,protocol.seeds) || ...
        checkpoint.wall_time_seconds ~= protocol.wall_time_seconds || ...
        numel(checkpoint.rows) ~= numel(protocol.seeds) || ...
        numel(checkpoint.completed) ~= numel(protocol.seeds)
    error('ISYMREG:InvalidWallClockCheckpoint', ...
        'The wall-clock checkpoint does not match the requested protocol.');
end

end

function isr = wall_clock_configuration(isr,response_name,wall_time_seconds)

isr = isymreg_project_sample_config(isr,response_name,'wall_clock');
isr.runcontrol.timeout = wall_time_seconds;

end

function validate_protocol_options(response_name,wall_time_seconds,seeds,diagnostic,sample_seed)

validateattributes(wall_time_seconds,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(seeds,{'numeric'}, ...
    {'vector','real','finite','integer','nonempty'});
if numel(unique(seeds)) ~= numel(seeds)
    error('ISYMREG:InvalidWallClockSeeds','Wall-clock benchmark seeds must be distinct.');
end
canonical_seeds = 20260814:20260818;
canonical = strcmp(response_name,'CU') && wall_time_seconds == 60 && ...
    isequal(seeds,canonical_seeds) && sample_seed == canonical_seeds(1);
if ~canonical && ~diagnostic
    error('ISYMREG:NoncanonicalWallClockProtocol', ...
        'The measured wall-clock protocol requires CU, 60 seconds, and seeds 20260814:20260818.');
end

end

function protocol = build_protocol(protocol_id,status,response_name, ...
        wall_time_seconds,seeds,sample,sample_sha256)

protocol.schema_version = 1;
protocol.protocol_id = protocol_id;
protocol.status = status;
protocol.dataset = 'ISYMREG_PROJECT_SAMPLE';
protocol.response = response_name;
protocol.sample_sha256 = sample_sha256;
protocol.seeds = seeds;
protocol.wall_time_seconds = wall_time_seconds;
protocol.train_count = numel(sample.indices.train);
protocol.validation_count = numel(sample.indices.validation);
protocol.test_count = numel(sample.indices.test);
protocol.feature_count = size(sample.feature_values,2);
protocol.scaler = 'training-max-absolute';
protocol.precision = 64;
protocol.population_size = 100;
protocol.populations = 1;
protocol.ncycles_per_iteration = 10;
protocol.max_depth = 4;
protocol.maxsize = 30;
protocol.max_genes = 5;
protocol.isymreg_operator_set = 'times;minus;plus;square';
protocol.pysr_operator_set = '+;-;*;square';
protocol.constant_optimization = false;
protocol.annealing = false;
protocol.parallel_mode = 'serial';
protocol.test_policy = ...
    'Each seed is selected on validation; all predefined seeds are reported without test-based seed selection.';

end

function row = build_isymreg_row(isr,model,protocol,seed,total_seconds)

audit = isymreg_get_test_audit(isr,model);
if audit.evaluation_count ~= 1 || ~audit.available
    error('ISYMREG:InvalidWallClockTestAudit', ...
        'Seed %d must have one available locked test audit.',seed);
end
response_column = isr.userdata.scaler.columns;
test_actual = isymreg_inverse_scaler( ...
    audit.response,isr.userdata.scaler,response_column);
test_prediction = isymreg_inverse_scaler( ...
    audit.prediction,isr.userdata.scaler,response_column);
test_metrics = isymreg_regression_metrics(test_actual,test_prediction);
validation_actual = isymreg_inverse_scaler( ...
    isr.userdata.yval,isr.userdata.scaler,response_column);
validation_prediction = isymreg_inverse_scaler( ...
    model.val.ypred,isr.userdata.scaler,response_column);
validation_metrics = isymreg_regression_metrics( ...
    validation_actual,validation_prediction);
training_response = isymreg_inverse_scaler( ...
    isr.userdata.ytrain,isr.userdata.scaler,response_column);
response_range = max(training_response)-min(training_response);
selection = isr.results.selection;
evaluations = isr.results.search_evaluations;
equation = model_equation(model);
row = empty_run_row;
row.protocol_id = protocol.protocol_id;
row.schema_version = protocol.schema_version;
row.engine = 'ISYMREG';
row.status = protocol.status;
row.dataset = protocol.dataset;
row.response = protocol.response;
row.partition = 'Untouched test';
row.sample_count = protocol.test_count;
row.sample_sha256 = protocol.sample_sha256;
row.seed = seed;
row.wall_time_seconds = protocol.wall_time_seconds;
row.actual_search_evaluations = evaluations.fitness_calls;
row.population_slots = evaluations.population_slots;
row.generations = evaluations.generations;
row.population_size = protocol.population_size;
row.populations = protocol.populations;
row.precision = protocol.precision;
row.scaler = protocol.scaler;
row.train_count = protocol.train_count;
row.validation_count = protocol.validation_count;
row.test_count = protocol.test_count;
row.validation_evaluation_count = selection.validation_evaluation_count;
row.valid_validation_count = selection.valid_validation_count;
row.test_evaluation_count = selection.test_evaluation_count;
row.search_seconds = isr.state.runTimeElapsed;
row.runtime_seconds = total_seconds;
row.selected_equation_index = selection.selected_hof_index;
row.selected_equation_sha256 = sha256_text(equation);
row.selected_equation = equation;
row.complexity = model.expComplexity;
row.training_loss = model.train.mse;
row.validation_rmse = validation_metrics.rmse;
row.r2 = test_metrics.r2;
row.original_rmse = test_metrics.rmse;
row.normalised_rmse = test_metrics.rmse/response_range;
row.model_scale_rmse = model.test.rmse;
row.response_range = response_range;
row.original_mae = test_metrics.mae;
row.genes = model.genes.num_genes;
row.nodes = model.numNodes;
row.operator_set = protocol.isymreg_operator_set;
row.max_depth = protocol.max_depth;
row.maxsize = NaN;
row.max_genes = protocol.max_genes;
row.constant_optimization = protocol.constant_optimization;
row.parallel_mode = protocol.parallel_mode;
row.engine_version = isr.info.version;
row.backend_version = version('-release');
row.platform = computer;

end

function row = empty_run_row

row = struct('protocol_id','','schema_version',1,'engine','','status','', ...
    'dataset','','response','','partition','','sample_count',NaN, ...
    'sample_sha256','','seed',NaN,'wall_time_seconds',NaN, ...
    'actual_search_evaluations',NaN,'population_slots',NaN, ...
    'generations',NaN,'population_size',NaN,'populations',NaN, ...
    'precision',NaN,'scaler','','train_count',NaN, ...
    'validation_count',NaN,'test_count',NaN, ...
    'validation_evaluation_count',NaN,'valid_validation_count',NaN, ...
    'test_evaluation_count',NaN,'search_seconds',NaN, ...
    'runtime_seconds',NaN,'selected_equation_index',NaN, ...
    'selected_equation_sha256','','selected_equation','', ...
    'complexity',NaN,'training_loss',NaN,'validation_rmse',NaN, ...
    'r2',NaN,'original_rmse',NaN,'normalised_rmse',NaN, ...
    'model_scale_rmse',NaN,'response_range',NaN,'original_mae',NaN, ...
    'genes',NaN,'nodes',NaN,'operator_set','','max_depth',NaN, ...
    'maxsize',NaN,'max_genes',NaN,'constant_optimization',false, ...
    'parallel_mode','','engine_version','','backend_version','', ...
    'platform','');

end

function rows = load_pysr_rows(output_folder,protocol)

csv_file = fullfile(output_folder,'pysr_project_sample_wallclock_runs.csv');
manifest_file = fullfile(output_folder,'pysr_project_sample_wallclock_manifest.json');
if exist(csv_file,'file') ~= 2 || exist(manifest_file,'file') ~= 2
    error('ISYMREG:MissingPySRWallClockResults', ...
        'Run sample/run_pysr_project_sample_wallclock.py before the MATLAB wall-clock benchmark.');
end
options = detectImportOptions(csv_file,'FileType','text');
text_names = {'protocol_id','engine','status','dataset','response','partition', ...
    'sample_sha256','scaler','parallel_mode','selected_equation_sha256', ...
    'selection_fingerprint_sha256','selected_equation','operator_set', ...
    'pysr_version','symbolic_regression_version','julia_version', ...
    'python_version','platform'};
text_names = intersect(text_names,options.VariableNames,'stable');
if ~isempty(text_names)
    options = setvartype(options,text_names,'char');
end
table_value = readtable(csv_file,options);
required = {'protocol_id','schema_version','engine','status','dataset', ...
    'response','partition','sample_count','sample_sha256','seed', ...
    'wall_time_seconds','actual_search_evaluations','population_size', ...
    'populations','precision','scaler','train_count','validation_count', ...
    'test_count','validation_evaluation_count','test_evaluation_count', ...
    'search_seconds','runtime_seconds','selected_equation_sha256', ...
    'selected_equation','complexity','validation_rmse','r2', ...
    'original_rmse','normalised_rmse','original_mae','genes','nodes', ...
    'operator_set','max_depth','maxsize','constant_optimization', ...
    'parallel_mode','feature_count'};
missing = setdiff(required,table_value.Properties.VariableNames,'stable');
if ~isempty(missing)
    error('ISYMREG:InvalidPySRWallClockResults', ...
        'PySR wall-clock CSV is missing: %s.',strjoin(missing,', '));
end
if height(table_value) ~= numel(protocol.seeds)
    error('ISYMREG:InvalidPySRWallClockResults', ...
        'PySR wall-clock CSV must contain exactly %d runs.',numel(protocol.seeds));
end
rows = table2struct(table_value);
seeds = reshape([rows.seed],1,[]);
if ~isequal(seeds,protocol.seeds)
    error('ISYMREG:InvalidPySRWallClockResults', ...
        'PySR wall-clock seed order does not match the paired protocol.');
end
for row_index = 1:numel(rows)
    row = rows(row_index);
    require_equal_text(row,'protocol_id',protocol.protocol_id);
    require_equal_text(row,'engine','PySR');
    require_equal_text(row,'status',protocol.status);
    require_equal_text(row,'dataset',protocol.dataset);
    require_equal_text(row,'response',protocol.response);
    require_equal_text(row,'partition','Untouched test');
    require_equal_text(row,'sample_sha256',protocol.sample_sha256);
    require_equal_text(row,'scaler',protocol.scaler);
    require_equal_text(row,'operator_set',protocol.pysr_operator_set);
    require_equal_text(row,'parallel_mode',protocol.parallel_mode);
    require_equal_numeric(row,'schema_version',protocol.schema_version);
    require_equal_numeric(row,'wall_time_seconds',protocol.wall_time_seconds);
    require_equal_numeric(row,'population_size',protocol.population_size);
    require_equal_numeric(row,'populations',protocol.populations);
    require_equal_numeric(row,'precision',protocol.precision);
    require_equal_numeric(row,'train_count',protocol.train_count);
    require_equal_numeric(row,'validation_count',protocol.validation_count);
    require_equal_numeric(row,'test_count',protocol.test_count);
    require_equal_numeric(row,'sample_count',protocol.test_count);
    require_equal_numeric(row,'test_evaluation_count',1);
    require_equal_numeric(row,'feature_count',protocol.feature_count);
    require_equal_numeric(row,'max_depth',protocol.max_depth);
    require_equal_numeric(row,'maxsize',protocol.maxsize);
    if logical_value(row.constant_optimization)
        error('ISYMREG:InvalidPySRWallClockResults', ...
            'PySR constant optimisation must be disabled for this protocol.');
    end
    if ~isfinite(row.actual_search_evaluations) || row.actual_search_evaluations <= 0
        error('ISYMREG:InvalidPySRWallClockResults', ...
            'PySR actual search evaluations must be positive.');
    end
    if row.search_seconds < 0.9*protocol.wall_time_seconds
        error('ISYMREG:InvalidPySRWallClockResults', ...
            'PySR search stopped materially before the wall-clock budget.');
    end
    if isempty(row.selected_equation) || ...
            ~strcmpi(row.selected_equation_sha256,sha256_text(row.selected_equation))
        error('ISYMREG:InvalidPySRWallClockResults', ...
            'A PySR selected equation digest is invalid.');
    end
end
manifest = jsondecode(fileread(manifest_file));
if ~strcmp(manifest.protocol_id,protocol.protocol_id) || ...
        manifest.wall_time_seconds_per_seed ~= protocol.wall_time_seconds || ...
        ~isequal(reshape(manifest.seeds,1,[]),protocol.seeds) || ...
        ~logical(manifest.test_policy.all_selections_frozen_before_test) || ...
        logical(manifest.test_policy.seed_selection_on_test)
    error('ISYMREG:InvalidPySRWallClockManifest', ...
        'The PySR wall-clock manifest does not match the locked protocol.');
end

end

function aggregate = build_aggregate(isymreg_rows,pysr_rows,seeds)

aggregate.seeds = seeds;
aggregate.isymreg = aggregate_engine(isymreg_rows);
aggregate.pysr = aggregate_engine(pysr_rows);
isymreg_rmse = reshape([isymreg_rows.original_rmse],1,[]);
pysr_rmse = reshape([pysr_rows.original_rmse],1,[]);
aggregate.paired_rmse_difference = isymreg_rmse-pysr_rmse;
aggregate.isymreg_wins = sum(isymreg_rmse < pysr_rmse);
aggregate.pysr_wins = sum(pysr_rmse < isymreg_rmse);
aggregate.ties = sum(isymreg_rmse == pysr_rmse);

end

function summary = aggregate_engine(rows)

names = {'actual_search_evaluations','search_seconds','validation_rmse', ...
    'r2','original_rmse','original_mae','normalised_rmse','complexity'};
summary.run_count = numel(rows);
for name_index = 1:numel(names)
    name = names{name_index};
    values = reshape([rows.(name)],1,[]);
    summary.(name) = distribution_summary(values);
end

end

function summary = distribution_summary(values)

values = sort(values(isfinite(values)));
summary.median = interpolated_quantile(values,0.5);
summary.q1 = interpolated_quantile(values,0.25);
summary.q3 = interpolated_quantile(values,0.75);
summary.minimum = min(values);
summary.maximum = max(values);

end

function value = interpolated_quantile(values,probability)

if isempty(values)
    value = NaN;
    return;
end
position = 1+(numel(values)-1)*probability;
lower_index = floor(position);
upper_index = ceil(position);
fraction = position-lower_index;
value = values(lower_index)*(1-fraction)+values(upper_index)*fraction;

end

function table_value = build_combined_table(isymreg_rows,pysr_rows)

rows = [num2cell(isymreg_rows(:));num2cell(pysr_rows(:))];
count = numel(rows);
engine = cell(count,1);
seed = zeros(count,1);
wall_time_seconds = zeros(count,1);
actual_search_evaluations = zeros(count,1);
search_seconds = zeros(count,1);
validation_evaluation_count = zeros(count,1);
test_evaluation_count = zeros(count,1);
validation_rmse = zeros(count,1);
test_rmse = zeros(count,1);
test_mae = zeros(count,1);
test_r2 = zeros(count,1);
normalised_rmse = zeros(count,1);
complexity = zeros(count,1);
genes = zeros(count,1);
selected_equation = cell(count,1);
selected_equation_sha256 = cell(count,1);
for index = 1:count
    row = rows{index};
    engine{index} = text_value(row.engine);
    seed(index) = row.seed;
    wall_time_seconds(index) = row.wall_time_seconds;
    actual_search_evaluations(index) = row.actual_search_evaluations;
    search_seconds(index) = row.search_seconds;
    validation_evaluation_count(index) = row.validation_evaluation_count;
    test_evaluation_count(index) = row.test_evaluation_count;
    validation_rmse(index) = row.validation_rmse;
    test_rmse(index) = row.original_rmse;
    test_mae(index) = row.original_mae;
    test_r2(index) = row.r2;
    normalised_rmse(index) = row.normalised_rmse;
    complexity(index) = row.complexity;
    genes(index) = row.genes;
    selected_equation{index} = text_value(row.selected_equation);
    selected_equation_sha256{index} = text_value(row.selected_equation_sha256);
end
table_value = table(engine,seed,wall_time_seconds,actual_search_evaluations, ...
    search_seconds,validation_evaluation_count,test_evaluation_count, ...
    validation_rmse,test_rmse,test_mae,test_r2,normalised_rmse, ...
    complexity,genes,selected_equation,selected_equation_sha256);

end

function table_value = build_aggregate_table(aggregate)

engines = {'ISYMREG';'PySR'};
items = {aggregate.isymreg;aggregate.pysr};
median_test_rmse = zeros(2,1);
q1_test_rmse = zeros(2,1);
q3_test_rmse = zeros(2,1);
median_test_r2 = zeros(2,1);
q1_test_r2 = zeros(2,1);
q3_test_r2 = zeros(2,1);
median_search_evaluations = zeros(2,1);
median_search_seconds = zeros(2,1);
for index = 1:2
    item = items{index};
    median_test_rmse(index) = item.original_rmse.median;
    q1_test_rmse(index) = item.original_rmse.q1;
    q3_test_rmse(index) = item.original_rmse.q3;
    median_test_r2(index) = item.r2.median;
    q1_test_r2(index) = item.r2.q1;
    q3_test_r2(index) = item.r2.q3;
    median_search_evaluations(index) = item.actual_search_evaluations.median;
    median_search_seconds(index) = item.search_seconds.median;
end
table_value = table(engines,median_test_rmse,q1_test_rmse,q3_test_rmse, ...
    median_test_r2,q1_test_r2,q3_test_r2,median_search_evaluations, ...
    median_search_seconds,'VariableNames',{'Engine','MedianTestRMSE', ...
    'Q1TestRMSE','Q3TestRMSE','MedianTestR2','Q1TestR2','Q3TestR2', ...
    'MedianSearchEvaluations','MedianSearchSeconds'});

end

function write_report(file_name,protocol,isymreg_rows,pysr_rows,aggregate,sample)

fid = fopen(file_name,'w','n','UTF-8');
if fid == -1
    error('ISYMREG:WallClockReportWriteFailed','Could not write %s.',file_name);
end
cleanup = onCleanup(@() close_file(fid));
fprintf(fid,'%s\n','<!doctype html><html lang="en"><head><meta charset="utf-8">');
fprintf(fid,'%s\n','<title>ISYMREG–PySR Equal-Wall-Clock Five-Seed Benchmark</title>');
fprintf(fid,'%s\n',['<style>*{box-sizing:border-box}body{font-family:Arial,Helvetica,sans-serif;color:#000;background:#edf1f4;margin:0}' ...
    'main{max-width:1240px;margin:24px auto;background:#fff;padding:38px;border:1px solid #999}h1,h2,h3,p,li,th,td,strong,span,a,code{color:#000}' ...
    'h1{margin-top:0}table{width:100%;border-collapse:collapse;margin:16px 0 28px}th,td{border:1px solid #777;padding:9px;text-align:left;vertical-align:top;font-variant-numeric:tabular-nums}' ...
    'th{background:#e8e8e8}.kpis{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}.kpi{border:1px solid #777;padding:15px;background:#fafafa}' ...
    '.kpi strong{display:block;font-size:22px}.note{border-left:4px solid #000;padding:12px 16px;background:#f2f2f2}.chart{width:100%;height:auto;border:1px solid #aaa;background:#fff}' ...
    '.grid{stroke:#ddd;stroke-width:1}.axis{stroke:#000;stroke-width:1}.range{stroke:#000;stroke-width:2}.iqr{fill:#bbb;stroke:#000}.median{stroke:#000;stroke-width:3}.point{fill:#fff;stroke:#000;stroke-width:1.5}' ...
    '.tick{font:11px Arial;fill:#000;text-anchor:middle}.label{font:bold 13px Arial;fill:#000;text-anchor:end}.value{font:bold 11px Arial;fill:#000}' ...
    '@media(max-width:800px){.kpis{grid-template-columns:1fr 1fr}main{margin:0;padding:20px}}@media print{body{background:#fff}main{border:0;margin:0;max-width:none}}</style></head><body><main>']);
fprintf(fid,'<h1>ISYMREG–PySR Equal-Wall-Clock Five-Seed Benchmark</h1>');
fprintf(fid,'<p>Protocol <strong>%s</strong> · generated %s</p>', ...
    html_escape(protocol.protocol_id),datestr(now,'dd-mmm-yyyy HH:MM:SS'));
fprintf(fid,'<p class="note">Each engine receives %.0f seconds of search time for each of five predefined paired seeds. Every model is selected on validation data. Test results are aggregated across all predefined seeds and are never used to select a seed.</p>',protocol.wall_time_seconds);
fprintf(fid,'<div class="kpis">');
write_kpi(fid,'Seeds',num2str(numel(protocol.seeds)));
write_kpi(fid,'Budget per engine',sprintf('%.0f s × %d',protocol.wall_time_seconds,numel(protocol.seeds)));
write_kpi(fid,'Train / validation / test',sprintf('%d / %d / %d',protocol.train_count,protocol.validation_count,protocol.test_count));
write_kpi(fid,'Rank / condition',sprintf('%d/15 · %.2f',sample.audit.effective_rank,sample.audit.condition_number));
fprintf(fid,'</div><h2>Test RMSE distribution</h2>%s', ...
    distribution_svg(isymreg_rows,pysr_rows,'original_rmse','Test RMSE',false));
fprintf(fid,'<h2>Search throughput distribution</h2>%s', ...
    distribution_svg(isymreg_rows,pysr_rows,'actual_search_evaluations','Search evaluations',true));
fprintf(fid,'<h2>Aggregate results</h2><table><thead><tr><th>Engine</th><th>Test RMSE median [Q1, Q3]</th><th>Test R² median [Q1, Q3]</th><th>Median evaluations</th><th>Median search time</th><th>Median complexity</th></tr></thead><tbody>');
write_aggregate_row(fid,'ISYMREG',aggregate.isymreg);
write_aggregate_row(fid,'PySR',aggregate.pysr);
fprintf(fid,'</tbody></table><p><strong>Paired RMSE wins:</strong> ISYMREG %d · PySR %d · ties %d.</p>', ...
    aggregate.isymreg_wins,aggregate.pysr_wins,aggregate.ties);
fprintf(fid,'<h2>Paired seed audit</h2><table><thead><tr><th>Seed</th><th>ISYMREG evals</th><th>PySR evals</th><th>ISYMREG RMSE</th><th>PySR RMSE</th><th>ISYMREG R²</th><th>PySR R²</th><th>Winner</th></tr></thead><tbody>');
for index = 1:numel(protocol.seeds)
    irow = isymreg_rows(index);
    prow = pysr_rows(index);
    winner = 'Tie';
    if irow.original_rmse < prow.original_rmse
        winner = 'ISYMREG';
    elseif prow.original_rmse < irow.original_rmse
        winner = 'PySR';
    end
    fprintf(fid,'<tr><td>%d</td><td>%.0f</td><td>%.0f</td><td>%.8g</td><td>%.8g</td><td>%.8g</td><td>%.8g</td><td>%s</td></tr>', ...
        protocol.seeds(index),irow.actual_search_evaluations, ...
        prow.actual_search_evaluations,irow.original_rmse,prow.original_rmse, ...
        irow.r2,prow.r2,winner);
end
fprintf(fid,'</tbody></table><h2>Selected equations</h2><table><thead><tr><th>Engine</th><th>Seed</th><th>Complexity</th><th>Validation RMSE</th><th>Equation</th><th>SHA-256</th></tr></thead><tbody>');
write_equation_rows(fid,isymreg_rows);
write_equation_rows(fid,pysr_rows);
fprintf(fid,'</tbody></table>');
fprintf(fid,'%s',['<h2>Interpretation boundary</h2><ul>' ...
    '<li>Wall-clock stopping is inherently less reproducible than a fixed evaluation count; actual seconds and evaluations are reported for every run.</li>' ...
    '<li>Candidate evaluations are not equal FLOPs. ISYMREG evaluates multigene models and fits linear weights, while PySR evaluates a single expression tree.</li>' ...
    '<li>The five test audits quantify predefined-seed variability; no best seed is promoted as the final model.</li>' ...
    '</ul><p><a href="ISYMREG_PySR_wallclock_runs.csv">Download paired runs</a> · <a href="ISYMREG_PySR_wallclock_aggregate.csv">Download aggregate statistics</a> · <a href="ISYMREG_PySR_sample_comparison.html">Open fixed-evaluation baseline</a></p>' ...
    '<p>PySR configuration follows the official <a href="https://ai.damtp.cam.ac.uk/pysr/api/">API reference</a>.</p></main></body></html>']);
fclose(fid);
clear cleanup

end

function svg = distribution_svg(isymreg_rows,pysr_rows,field_name,axis_label,use_log)

values = {[isymreg_rows.(field_name)],[pysr_rows.(field_name)]};
labels = {'ISYMREG','PySR'};
if use_log
    values = cellfun(@(item) log10(item),values,'UniformOutput',false);
end
all_values = [values{:}];
minimum = min(all_values);
maximum = max(all_values);
if maximum <= minimum
    maximum = minimum+1;
end
left = 170;
right = 770;
ys = [90 180];
tick_parts = cell(1,5);
for tick_index = 0:4
    fraction = tick_index/4;
    x = left+fraction*(right-left);
    tick_value = minimum+fraction*(maximum-minimum);
    if use_log
        tick_text = sprintf('%.3g',10^tick_value);
    else
        tick_text = sprintf('%.4g',tick_value);
    end
    tick_parts{tick_index+1} = sprintf('<line class="grid" x1="%.2f" y1="35" x2="%.2f" y2="215"/><text class="tick" x="%.2f" y="238">%s</text>',x,x,x,tick_text);
end
engine_parts = cell(1,2);
for engine_index = 1:2
    item = values{engine_index};
    summary = distribution_summary(item);
    y = ys(engine_index);
    min_x = map_value(summary.minimum,minimum,maximum,left,right);
    max_x = map_value(summary.maximum,minimum,maximum,left,right);
    q1_x = map_value(summary.q1,minimum,maximum,left,right);
    q3_x = map_value(summary.q3,minimum,maximum,left,right);
    median_x = map_value(summary.median,minimum,maximum,left,right);
    point_parts = cell(1,numel(item));
    for point_index = 1:numel(item)
        point_x = map_value(item(point_index),minimum,maximum,left,right);
        offset = (point_index-3)*5;
        point_parts{point_index} = sprintf('<circle class="point" cx="%.2f" cy="%.2f" r="4"><title>%s seed %d: %.8g</title></circle>', ...
            point_x,y+offset,labels{engine_index},point_index,item(point_index));
    end
    engine_parts{engine_index} = [sprintf('<text class="label" x="150" y="%.2f">%s</text><line class="range" x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f"/><rect class="iqr" x="%.2f" y="%.2f" width="%.2f" height="30"/><line class="median" x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f"/>', ...
        y+4,labels{engine_index},min_x,y,max_x,y,q1_x,y-15,max(q3_x-q1_x,1),median_x,y-18,median_x,y+18) point_parts{:}];
end
suffix = '';
if use_log
    suffix = ' · logarithmic axis';
end
svg = ['<svg class="chart" viewBox="0 0 840 260" role="img">' ...
    tick_parts{:} engine_parts{:} ...
    sprintf('<text class="value" x="420" y="255" text-anchor="middle">%s%s</text></svg>',axis_label,suffix)];

end

function value = map_value(input,minimum,maximum,left,right)

value = left+(input-minimum)/(maximum-minimum)*(right-left);

end

function write_aggregate_row(fid,name,item)

fprintf(fid,'<tr><td>%s</td><td>%.8g [%.8g, %.8g]</td><td>%.8g [%.8g, %.8g]</td><td>%.0f</td><td>%.3f s</td><td>%.8g</td></tr>', ...
    name,item.original_rmse.median,item.original_rmse.q1,item.original_rmse.q3, ...
    item.r2.median,item.r2.q1,item.r2.q3, ...
    item.actual_search_evaluations.median,item.search_seconds.median, ...
    item.complexity.median);

end

function write_equation_rows(fid,rows)

for index = 1:numel(rows)
    row = rows(index);
    fprintf(fid,'<tr><td>%s</td><td>%d</td><td>%.8g</td><td>%.8g</td><td>%s</td><td><code>%s</code></td></tr>', ...
        html_escape(text_value(row.engine)),row.seed,row.complexity, ...
        row.validation_rmse,html_escape(text_value(row.selected_equation)), ...
        html_escape(text_value(row.selected_equation_sha256)));
end

end

function equation = model_equation(model)

weights = model.genes.geneWeights;
if iscell(weights) && isscalar(weights)
    weights = weights{1};
end
weights = weights(:);
parts = cell(1,model.genes.num_genes+1);
parts{1} = sprintf('%.16g',weights(1));
for gene_index = 1:model.genes.num_genes
    parts{gene_index+1} = sprintf('%+.16g*(%s)',weights(gene_index+1), ...
        model.genes.geneStrs{gene_index});
end
equation = strjoin(parts,' ');

end

function require_equal_text(row,name,expected)

actual = text_value(row.(name));
if ~strcmp(actual,expected)
    error('ISYMREG:InvalidPySRWallClockResults', ...
        'PySR field %s must equal %s but was %s.',name,expected,actual);
end

end

function require_equal_numeric(row,name,expected)

actual = row.(name);
if ~isnumeric(actual) || ~isscalar(actual) || ~isfinite(actual) || actual ~= expected
    error('ISYMREG:InvalidPySRWallClockResults', ...
        'PySR field %s must equal %g.',name,expected);
end

end

function value = logical_value(input)

if islogical(input)
    value = isscalar(input) && input;
elseif isnumeric(input)
    value = isscalar(input) && input == 1;
else
    text = text_value(input);
    value = strcmpi(text,'true') || strcmp(text,'1');
end

end

function digest = sha256_file(file_name)

fid = fopen(file_name,'rb');
if fid == -1
    error('ISYMREG:WallClockHashFailed','Could not open %s.',file_name);
end
cleanup = onCleanup(@() close_file(fid));
bytes = fread(fid,Inf,'*uint8');
fclose(fid);
clear cleanup
digest = sha256_bytes(bytes);

end

function digest = sha256_text(value)

digest = sha256_bytes(unicode2native(value,'UTF-8'));

end

function digest = sha256_bytes(bytes)

engine = java.security.MessageDigest.getInstance('SHA-256');
engine.update(uint8(bytes(:)));
raw_digest = typecast(engine.digest(),'uint8');
digest = lower(reshape(dec2hex(raw_digest,2).',1,[]));

end

function value = text_value(input)

if ischar(input)
    value = input;
elseif isstring(input) && isscalar(input)
    value = char(input);
elseif iscategorical(input) && isscalar(input)
    value = char(input);
elseif isdatetime(input) && isscalar(input)
    value = char(input);
elseif isnumeric(input) && isscalar(input)
    value = num2str(input);
else
    value = '';
end

end

function value = html_escape(value)

value = text_value(value);
value = strrep(value,'&','&amp;');
value = strrep(value,'<','&lt;');
value = strrep(value,'>','&gt;');
value = strrep(value,'"','&quot;');
value = strrep(value,'''','&#39;');

end

function write_kpi(fid,label,value)

fprintf(fid,'<div class="kpi"><span>%s</span><strong>%s</strong></div>', ...
    html_escape(label),html_escape(value));

end

function close_file(fid)

if isnumeric(fid) && isscalar(fid) && fid >= 0
    open_files = fopen('all');
    if any(open_files == fid)
        fclose(fid);
    end
end

end

function value = option_value(options,name,default_value)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end

end
