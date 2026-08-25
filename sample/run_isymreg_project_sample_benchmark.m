function benchmark = run_isymreg_project_sample_benchmark(options)

if nargin < 1 || isempty(options)
    options = struct;
end
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));
sample = isymreg_load_project_sample();
response_name = upper(text_value(option_value(options,'response','CU')));
profile = text_value(option_value(options,'profile','fair_budget'));
seed = option_value(options,'seed',sample.seed);
compare_pysr = option_value(options,'compare_pysr',strcmpi(profile,'fair_budget'));
output_folder = option_value(options,'output_folder', ...
    fullfile(repository_root,'Results','sample_benchmark','fair_budget_v2'));
if strcmpi(profile,'fair_budget') && seed ~= sample.seed
    error('ISYMREG:InvalidFairBenchmarkSeed', ...
        'The fair benchmark requires the canonical seed %d.',sample.seed);
end
if exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end

protocol = benchmark_protocol(repository_root,sample,response_name,profile,seed);
configuration = @(isr) isymreg_project_sample_config(isr,response_name,profile);
total_timer = tic;
isr = isymreg_run(configuration,seed);
total_seconds = toc(total_timer);
model = isymreg_model_to_struct(isr,'selected',false,false,true);
if ~model.valid
    error('ISYMREG:BenchmarkModelInvalid','The selected sample benchmark model is invalid.');
end
[isymreg_row,test_metrics] = build_isymreg_row(isr,model,protocol,total_seconds);
if compare_pysr
    pysr_row = load_pysr_row(output_folder,protocol);
else
    pysr_row = empty_pysr_row(protocol,'Comparison disabled for this run.');
end

report_data.external_comparison = pysr_row;
report_data.export_data = true;
report_base = fullfile(output_folder,['ISYMREG_project_sample_' response_name '_report']);
export_files = isymreg_model_report(isr,model,report_base,true,report_data);
figure_files = isymreg_generate_figure_2(output_folder);

benchmark.schema_version = 2;
benchmark.protocol_id = protocol.protocol_id;
benchmark.protocol = protocol;
benchmark.sample_name = sample.name;
benchmark.sample_sha256 = protocol.sample_sha256;
benchmark.response = response_name;
benchmark.profile = profile;
benchmark.seed = seed;
benchmark.runtime_seconds = total_seconds;
benchmark.test_metrics = test_metrics;
benchmark.measurements.isymreg = isymreg_row;
benchmark.measurements.pysr = pysr_row;
benchmark.isr = isr;
benchmark.model = model;
benchmark.pysr = pysr_row;
benchmark.report_file = [report_base '.htm'];
benchmark.report_exports = export_files;
benchmark.figure_files = figure_files;
benchmark.comparison_file = fullfile(output_folder,'ISYMREG_PySR_sample_comparison.html');
save(fullfile(output_folder,['ISYMREG_project_sample_' response_name '_benchmark.mat']),'benchmark','-v7.3');
writetable(struct2table(isymreg_row), ...
    fullfile(output_folder,'isymreg_project_sample_results.csv'));
write_benchmark_summary(benchmark.comparison_file,benchmark,sample);

end

function protocol = benchmark_protocol(repository_root,sample,response_name,profile,seed)

configuration = isymreg_project_sample_config(isymreg_defaults(),response_name,profile);
sample_file = fullfile(repository_root,'sample','isymreg_project_sample.mat');
protocol.schema_version = 2;
protocol.protocol_id = 'isymreg-pysr-fair-v2';
protocol.dataset = 'ISYMREG_PROJECT_SAMPLE';
protocol.sample_file = sample_file;
protocol.sample_sha256 = sha256_file(sample_file);
protocol.response = response_name;
protocol.seed = seed;
protocol.scaler = 'training-max-absolute';
protocol.precision = 64;
protocol.train_count = numel(sample.indices.train);
protocol.validation_count = numel(sample.indices.validation);
protocol.test_count = numel(sample.indices.test);
protocol.feature_count = size(sample.feature_values,2);
protocol.population_size = configuration.runcontrol.pop_size;
protocol.generations = configuration.runcontrol.num_gen;
protocol.configured_max_evals = protocol.population_size*protocol.generations;
protocol.populations = 1;
protocol.parallel_mode = 'serial';
protocol.selection = 'minimum validation RMSE, then complexity, training loss, equation text, and row index';
protocol.test_policy = 'one evaluation after validation selection is frozen';
protocol.isymreg_operator_set = strjoin(configuration.nodes.functions.name,';');
protocol.pysr_operator_set = '+;-;*;square';
protocol.isymreg_max_depth = configuration.treedef.max_depth;
protocol.isymreg_max_genes = configuration.genes.max_genes;
protocol.pysr_max_depth = 4;
protocol.pysr_maxsize = 30;
protocol.pysr_constant_optimization = false;
protocol.pysr_deterministic = true;
protocol.isymreg_refinement = configuration.evolution.refinement.enable;
protocol.isymreg_annealing = configuration.evolution.annealing.enable;
protocol.isymreg_environmental_selection = configuration.selection.environmental.enable;
protocol.diversity_recovery_enabled = configuration.evolution.diversity_recovery.enable;
protocol.feature_seed_fraction = configuration.evolution.diversity_recovery.feature_seed_fraction;
protocol.reproduction_reward_weight = ...
    configuration.evolution.operator_adaptation.reproduction_reward_weight;

end

function [row,test_metrics] = build_isymreg_row(isr,model,protocol,total_seconds)

response_column = isr.userdata.scaler.columns;
test_audit = isymreg_get_test_audit(isr,model);
test_actual_raw = isymreg_inverse_scaler(test_audit.response,isr.userdata.scaler,response_column);
test_prediction_raw = isymreg_inverse_scaler(test_audit.prediction,isr.userdata.scaler,response_column);
test_metrics = isymreg_regression_metrics(test_actual_raw,test_prediction_raw);
validation_actual_raw = isymreg_inverse_scaler(isr.userdata.yval,isr.userdata.scaler,response_column);
validation_prediction_raw = isymreg_inverse_scaler(model.val.ypred,isr.userdata.scaler,response_column);
validation_metrics = isymreg_regression_metrics(validation_actual_raw,validation_prediction_raw);
training_raw = isymreg_inverse_scaler(isr.userdata.ytrain,isr.userdata.scaler,response_column);
response_range = max(training_raw)-min(training_raw);
equation = model_equation(model);
selection = struct_field(isr.results,'selection',struct);
evaluations = struct_field(isr.results,'search_evaluations',struct);

row.protocol_id = protocol.protocol_id;
row.schema_version = protocol.schema_version;
row.engine = 'ISYMREG';
row.status = 'Measured';
row.dataset = protocol.dataset;
row.response = protocol.response;
row.partition = 'Untouched test';
row.sample_count = protocol.test_count;
row.sample_sha256 = protocol.sample_sha256;
row.seed = protocol.seed;
row.configured_max_evals = protocol.configured_max_evals;
row.actual_search_evaluations = numeric_field(evaluations,'fitness_calls',NaN);
row.population_slots = numeric_field(evaluations,'population_slots',protocol.configured_max_evals);
row.fitness_cache_hits = numeric_field(evaluations,'fitness_cache_hits',NaN);
row.population_size = protocol.population_size;
row.populations = protocol.populations;
row.generations = protocol.generations;
row.ncycles_per_iteration = NaN;
row.precision = protocol.precision;
row.scaler = protocol.scaler;
row.train_count = protocol.train_count;
row.validation_count = protocol.validation_count;
row.test_count = protocol.test_count;
row.validation_evaluation_count = numeric_field(selection,'validation_evaluation_count', ...
    numeric_field(selection,'candidate_count',NaN));
row.valid_validation_count = numeric_field(selection,'valid_validation_count',NaN);
row.test_evaluation_count = numeric_field(selection,'test_evaluation_count',test_audit.evaluation_count);
row.warmup_seconds = 0;
row.search_seconds = numeric_field(isr.state,'runTimeElapsed',NaN);
row.validation_selection_seconds = NaN;
row.test_seconds = NaN;
row.runtime_seconds = total_seconds;
row.selected_equation_index = numeric_field(selection,'selected_hof_index',NaN);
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
row.isymreg_version = text_field(isr.info,'version','ISYMREG');
row.matlab_version = version;
row.matlab_release = version('-release');
row.platform = computer;
row.feature_count = protocol.feature_count;
row.operator_set = protocol.isymreg_operator_set;
row.max_depth = protocol.isymreg_max_depth;
row.max_genes = protocol.isymreg_max_genes;
row.refinement_enabled = protocol.isymreg_refinement;
row.annealing_enabled = protocol.isymreg_annealing;
row.environmental_selection = protocol.isymreg_environmental_selection;
row.diversity_recovery_enabled = protocol.diversity_recovery_enabled;
row.feature_seed_fraction = protocol.feature_seed_fraction;
row.reproduction_reward_weight = protocol.reproduction_reward_weight;

end

function row = load_pysr_row(output_folder,protocol)

row = empty_pysr_row(protocol,'Not executed on this machine.');
result_file = fullfile(output_folder,'pysr_project_sample_results.csv');
if exist(result_file,'file') ~= 2
    return;
end
import_options = detectImportOptions(result_file,'PreserveVariableNames',true);
text_columns = {'protocol_id','name','engine','status','dataset','response', ...
    'partition','sample_sha256','scaler','parallel_mode', ...
    'selected_equation_sha256','selection_fingerprint_sha256', ...
    'selected_equation','operator_set','pysr_version', ...
    'symbolic_regression_version','julia_version','python_version','platform'};
text_columns = intersect(text_columns,import_options.VariableNames,'stable');
import_options = setvartype(import_options,text_columns,'char');
results = readtable(result_file,import_options);
required = {'protocol_id','schema_version','engine','status','dataset','response', ...
    'partition','sample_count','sample_sha256','seed','configured_max_evals', ...
    'actual_search_evaluations','population_size','populations','precision', ...
    'scaler','train_count','validation_count','test_count','validation_evaluation_count', ...
    'test_evaluation_count', ...
    'search_seconds','runtime_seconds','selected_equation_sha256','selected_equation', ...
    'complexity','r2','original_rmse','normalised_rmse','model_scale_rmse', ...
    'response_range','original_mae','genes','nodes','feature_count','operator_set', ...
    'max_depth','maxsize','constant_optimization','parallel_mode','deterministic'};
missing = setdiff(required,results.Properties.VariableNames,'stable');
if ~isempty(missing)
    error('ISYMREG:InvalidPySRBenchmark', ...
        'The PySR result schema is stale or incomplete. Missing columns: %s.',strjoin(missing,', '));
end
responses = table_text_column(results,'response');
matches = find(strcmpi(responses,protocol.response));
if isempty(matches)
    error('ISYMREG:InvalidPySRBenchmark', ...
        'The PySR result does not contain the required response %s.',protocol.response);
end
if numel(matches) ~= 1
    error('ISYMREG:InvalidPySRBenchmark', ...
        'The PySR result must contain exactly one row for response %s.',protocol.response);
end
index = matches(1);
require_text_value(results,index,'protocol_id',protocol.protocol_id);
require_numeric_value(results,index,'schema_version',protocol.schema_version);
require_text_value(results,index,'engine','PySR');
require_text_value(results,index,'status','Measured');
require_text_value(results,index,'dataset',protocol.dataset);
require_text_value(results,index,'response',protocol.response);
require_text_value(results,index,'partition','Untouched test');
require_text_value(results,index,'sample_sha256',protocol.sample_sha256);
require_text_value(results,index,'scaler',protocol.scaler);
require_numeric_value(results,index,'seed',protocol.seed);
require_numeric_value(results,index,'configured_max_evals',protocol.configured_max_evals);
require_numeric_value(results,index,'population_size',protocol.population_size);
require_numeric_value(results,index,'populations',protocol.populations);
require_numeric_value(results,index,'precision',protocol.precision);
require_numeric_value(results,index,'train_count',protocol.train_count);
require_numeric_value(results,index,'validation_count',protocol.validation_count);
require_numeric_value(results,index,'test_count',protocol.test_count);
require_numeric_value(results,index,'sample_count',protocol.test_count);
require_numeric_value(results,index,'test_evaluation_count',1);
require_numeric_value(results,index,'feature_count',protocol.feature_count);
require_text_value(results,index,'operator_set',protocol.pysr_operator_set);
require_numeric_value(results,index,'max_depth',protocol.pysr_max_depth);
require_numeric_value(results,index,'maxsize',protocol.pysr_maxsize);
require_logical_value(results,index,'constant_optimization',protocol.pysr_constant_optimization);
require_text_value(results,index,'parallel_mode',protocol.parallel_mode);
require_logical_value(results,index,'deterministic',protocol.pysr_deterministic);
for column_index = 1:numel(results.Properties.VariableNames)
    name = results.Properties.VariableNames{column_index};
    value = table_scalar(results,index,name);
    row.(name) = value;
end
row.name = ['PySR validation-selected ' protocol.response];
if isempty(row.selected_equation) || ...
        ~strcmpi(row.selected_equation_sha256,sha256_text(row.selected_equation))
    error('ISYMREG:InvalidPySRBenchmark', ...
        'The selected PySR equation is empty or its SHA-256 digest does not match.');
end
if ~isfinite(row.actual_search_evaluations) || ...
        row.actual_search_evaluations < protocol.configured_max_evals
    error('ISYMREG:InvalidPySRBenchmark', ...
        'The PySR result must report at least %d actual search evaluations.', ...
        protocol.configured_max_evals);
end

end

function row = empty_pysr_row(protocol,status)

row.name = ['PySR validation-selected ' protocol.response];
row.protocol_id = protocol.protocol_id;
row.schema_version = protocol.schema_version;
row.engine = 'PySR';
row.status = status;
row.dataset = protocol.dataset;
row.response = protocol.response;
row.partition = 'Untouched test';
row.sample_count = protocol.test_count;
row.sample_sha256 = protocol.sample_sha256;
row.seed = protocol.seed;
row.configured_max_evals = protocol.configured_max_evals;
row.actual_search_evaluations = NaN;
row.population_size = protocol.population_size;
row.populations = protocol.populations;
row.precision = protocol.precision;
row.scaler = protocol.scaler;
row.train_count = protocol.train_count;
row.validation_count = protocol.validation_count;
row.test_count = protocol.test_count;
row.test_evaluation_count = NaN;
row.warmup_seconds = NaN;
row.search_seconds = NaN;
row.validation_selection_seconds = NaN;
row.test_seconds = NaN;
row.runtime_seconds = NaN;
row.selected_equation_index = NaN;
row.selected_equation_sha256 = '';
row.selected_equation = '';
row.complexity = NaN;
row.training_loss = NaN;
row.validation_rmse = NaN;
row.r2 = NaN;
row.original_rmse = NaN;
row.normalised_rmse = NaN;
row.model_scale_rmse = NaN;
row.response_range = NaN;
row.original_mae = NaN;
row.genes = NaN;
row.nodes = NaN;
row.feature_count = protocol.feature_count;
row.operator_set = '';
row.max_depth = protocol.pysr_max_depth;
row.maxsize = protocol.pysr_maxsize;
row.constant_optimization = protocol.pysr_constant_optimization;
row.parallel_mode = protocol.parallel_mode;
row.deterministic = protocol.pysr_deterministic;
row.pysr_version = '';
row.symbolic_regression_version = '';
row.julia_version = '';
row.python_version = '';
row.platform = '';

end

function write_benchmark_summary(summary_file,benchmark,sample)

fid = fopen(summary_file,'w','n','UTF-8');
if fid == -1
    error('ISYMREG:BenchmarkReportWriteFailed','Could not write %s.',summary_file);
end
cleanup = onCleanup(@() close_file(fid));
isymreg = benchmark.measurements.isymreg;
pysr = benchmark.measurements.pysr;
fprintf(fid,'%s\n','<!doctype html><html lang="en"><head><meta charset="utf-8">');
fprintf(fid,'%s\n','<title>ISYMREG–PySR Fair-Budget Stability v2</title>');
fprintf(fid,'%s\n',['<style>*{box-sizing:border-box}body{font-family:Arial,Helvetica,sans-serif;color:#000;background:#edf1f4;margin:0}' ...
    'main{max-width:1240px;margin:24px auto;background:#fff;padding:38px;border:1px solid #aaa}' ...
    'h1,h2,h3,p,li,th,td,strong,span,a,code,pre{color:#000}h1{margin-top:0}table{width:100%;border-collapse:collapse;margin:16px 0 28px}' ...
    'th,td{border:1px solid #777;padding:9px;text-align:left;vertical-align:top;font-variant-numeric:tabular-nums}th{background:#e8e8e8}' ...
    '.kpis{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}.kpi{border:1px solid #777;padding:15px;background:#fafafa}' ...
    '.kpi strong{display:block;font-size:22px}.note{border-left:4px solid #000;padding:12px 16px;background:#f2f2f2}' ...
    '.equation{white-space:pre-wrap;overflow-wrap:anywhere;border:1px solid #777;padding:12px;background:#fafafa}' ...
    '@media(max-width:800px){.kpis{grid-template-columns:1fr 1fr}main{margin:0;padding:20px}}' ...
    '@media print{body{background:#fff}main{border:0;margin:0;max-width:none}}</style></head><body><main>']);
fprintf(fid,'<h1>ISYMREG–PySR Fair-Budget Stability v2</h1><p>Protocol <strong>%s</strong> · generated %s</p>', ...
    html_escape(benchmark.protocol_id),datestr(now,'dd-mmm-yyyy HH:MM:SS'));
fprintf(fid,'<p class="note">Both engines use the identical MAT-file rows, the fixed 1,920/480/600 train/validation/test split, training-only max-absolute scaling, 64-bit arithmetic, serial execution, and seed %d. Search warm-up is excluded. The test partition is evaluated once only after validation selection is frozen.</p>',benchmark.seed);
fprintf(fid,'<h2>Canonical data contract</h2><div class="kpis">');
write_kpi(fid,'Samples',size(sample.feature_values,1));
write_kpi(fid,'Train / validation / test',sprintf('%d / %d / %d',benchmark.protocol.train_count,benchmark.protocol.validation_count,benchmark.protocol.test_count));
write_kpi(fid,'Feature system','8 + 7 = 15');
write_kpi(fid,'Rank / condition',sprintf('%d/15 · %.2f',sample.audit.effective_rank,sample.audit.condition_number));
fprintf(fid,'</div><p>Sample SHA-256: <code>%s</code>. dP_star and dT_star are excluded exact algebraic redundancies.</p>',benchmark.sample_sha256);
fprintf(fid,'<p><a href="Fig_2_sampling_feature_audit.png">Open Fig. 2 data audit</a> · <a href="ISYMREG_project_sample_%s_report.htm">Open the full ISYMREG validation report and comparison chart</a></p>',benchmark.response);
fprintf(fid,'<h2>Accuracy on the untouched test set</h2>');
fprintf(fid,'<table><thead><tr><th>Engine</th><th>Status</th><th>Test n</th><th>Test evaluations</th><th>R²</th><th>RMSE</th><th>MAE</th><th>Normalised RMSE</th><th>Complexity</th></tr></thead><tbody>');
write_accuracy_row(fid,isymreg);
write_accuracy_row(fid,pysr);
fprintf(fid,'</tbody></table>');
fprintf(fid,'<h2>Budget and timing audit</h2><table><thead><tr><th>Engine</th><th>Configured cap</th><th>Population slots</th><th>Actual search evaluations</th><th>Cache hits</th><th>Validation evaluations</th><th>Search time</th><th>Post-search / selection / test</th><th>Measured total</th><th>Warm-up excluded</th></tr></thead><tbody>');
fprintf(fid,'<tr><td>ISYMREG</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s (%s valid)</td><td>%s</td><td>%s</td><td>%s</td><td>0 s</td></tr>', ...
    format_integer(isymreg.configured_max_evals),format_integer(isymreg.population_slots), ...
    format_integer(isymreg.actual_search_evaluations),format_integer(isymreg.fitness_cache_hits), ...
    format_integer(isymreg.validation_evaluation_count), ...
    format_integer(isymreg.valid_validation_count),format_seconds(isymreg.search_seconds), ...
    format_seconds(isymreg.runtime_seconds-isymreg.search_seconds),format_seconds(isymreg.runtime_seconds));
fprintf(fid,'<tr><td>PySR</td><td>%s</td><td>N/A</td><td>%s</td><td>N/A</td><td>%s candidates</td><td>%s</td><td>%s selection + %s test</td><td>%s</td><td>%s</td></tr>', ...
    format_integer(pysr.configured_max_evals),format_integer(pysr.actual_search_evaluations), ...
    format_integer(pysr.validation_evaluation_count),format_seconds(pysr.search_seconds), ...
    format_seconds(pysr.validation_selection_seconds),format_seconds(pysr.test_seconds), ...
    format_seconds(pysr.runtime_seconds),format_seconds(pysr.warmup_seconds));
fprintf(fid,'</tbody></table><p class="note">The configured cap is 3,000 candidate evaluations. ISYMREG schedules 100 × 30 population slots and reports cache hits separately. PySR checks its maximum at cycle boundaries, so its recorded actual count can slightly exceed the configured cap. Candidate-evaluation parity does not imply equal FLOPs: ISYMREG fits a linear combination of up to five genes, while PySR evolves one expression tree.</p>');
fprintf(fid,'<h2>Search-space disclosure</h2><table><thead><tr><th>Setting</th><th>ISYMREG</th><th>PySR</th></tr></thead><tbody>');
write_setting_row(fid,'Operators',isymreg.operator_set,pysr.operator_set);
write_setting_row(fid,'Representation',sprintf('Up to %d genes; depth %d; fitted linear weights',isymreg.max_genes,isymreg.max_depth),'One expression tree');
write_setting_row(fid,'Constant local optimisation','Disabled','Disabled');
write_setting_row(fid,'Execution','Serial MATLAB double','Serial deterministic Julia Float64');
write_setting_row(fid,'Selection','Global Hall of Fame; minimum validation RMSE with deterministic tie-breaks','Equation Hall of Fame; same validation ordering implemented by the benchmark harness');
write_setting_row(fid,'diversity_recovery_enabled',text_value(isymreg.diversity_recovery_enabled),'Not applicable; PySR configuration unchanged');
write_setting_row(fid,'feature_seed_fraction',format_number(isymreg.feature_seed_fraction),'Not applicable; PySR configuration unchanged');
write_setting_row(fid,'reproduction_reward_weight',format_number(isymreg.reproduction_reward_weight),'Not applicable; PySR configuration unchanged');
fprintf(fid,'</tbody></table>');
fprintf(fid,'<h2>Selected equations</h2><h3>ISYMREG</h3><pre class="equation">%s</pre><p>SHA-256: <code>%s</code></p>', ...
    html_escape(isymreg.selected_equation),html_escape(isymreg.selected_equation_sha256));
fprintf(fid,'<h3>PySR</h3><pre class="equation">%s</pre><p>SHA-256: <code>%s</code></p>', ...
    html_escape(pysr.selected_equation),html_escape(pysr.selected_equation_sha256));
fprintf(fid,'<h2>Reproducibility record</h2><table><tbody>');
write_setting_row(fid,'Protocol',benchmark.protocol_id,benchmark.protocol_id);
write_setting_row(fid,'Sample SHA-256',benchmark.sample_sha256,pysr.sample_sha256);
write_setting_row(fid,'Seed',num2str(benchmark.seed),format_integer(pysr.seed));
write_setting_row(fid,'Precision',sprintf('%d-bit',isymreg.precision),[format_integer(pysr.precision) '-bit']);
write_setting_row(fid,'Versions',[isymreg.isymreg_version ' · MATLAB ' isymreg.matlab_release], ...
    [pysr_value(pysr,'pysr_version','N/A') ' · SymbolicRegression.jl ' pysr_value(pysr,'symbolic_regression_version','N/A') ' · Julia ' pysr_value(pysr,'julia_version','N/A')]);
fprintf(fid,'</tbody></table>');
fprintf(fid,'%s',['<h2>Interpretation boundary</h2><ul>' ...
    '<li>This is a fixed-split, single-seed, equal-candidate-budget baseline for CU; it is not a claim of universal superiority.</li>' ...
    '<li>Compare accuracy, complexity and runtime together. The engines use different representations and complexity definitions.</li>' ...
    '<li>The locked sample hash and one-time test counters are the primary leakage controls. A stale or mismatched PySR CSV is rejected instead of displayed.</li>' ...
    '</ul><h2>Reference</h2><p>PySR configuration follows the official <a href="https://ai.damtp.cam.ac.uk/pysr/api/">API reference</a> and <a href="https://ai.damtp.cam.ac.uk/pysr/v1.5.9/options/">options guide</a>.</p></main></body></html>']);
fclose(fid);
clear cleanup

end

function write_accuracy_row(fid,row)

fprintf(fid,'<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>', ...
    html_escape(row.engine),html_escape(row.status),format_integer(row.sample_count), ...
    format_integer(row.test_evaluation_count),format_number(row.r2), ...
    format_number(row.original_rmse),format_number(row.original_mae), ...
    format_number(row.normalised_rmse),format_number(row.complexity));

end

function write_setting_row(fid,label,isymreg_value,pysr_value_text)

fprintf(fid,'<tr><th>%s</th><td>%s</td><td>%s</td></tr>', ...
    html_escape(label),html_escape(isymreg_value),html_escape(pysr_value_text));

end

function write_kpi(fid,label,value)

if isnumeric(value)
    value = num2str(value);
end
fprintf(fid,'<div class="kpi"><span>%s</span><strong>%s</strong></div>', ...
    html_escape(label),html_escape(value));

end

function value = model_equation(model)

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
value = strjoin(parts,' ');

end

function require_text_value(table_value,index,name,expected)

actual = table_scalar(table_value,index,name);
if ~ischar(actual) || ~strcmp(actual,expected)
    error('ISYMREG:InvalidPySRBenchmark', ...
        'PySR field %s must equal "%s" but was "%s".',name,expected,text_value(actual));
end

end

function require_numeric_value(table_value,index,name,expected)

actual = table_scalar(table_value,index,name);
if ~isnumeric(actual) || ~isscalar(actual) || ~isfinite(actual) || actual ~= expected
    error('ISYMREG:InvalidPySRBenchmark', ...
        'PySR field %s must equal %g but was %s.',name,expected,text_value(actual));
end

end

function require_logical_value(table_value,index,name,expected)

actual = table_scalar(table_value,index,name);
if ischar(actual)
    if strcmpi(actual,'true')
        actual = true;
    elseif strcmpi(actual,'false')
        actual = false;
    end
end
if isnumeric(actual) && isscalar(actual) && isfinite(actual) && ismember(actual,[0 1])
    actual = logical(actual);
end
if ~islogical(actual) || ~isscalar(actual) || actual ~= expected
    error('ISYMREG:InvalidPySRBenchmark', ...
        'PySR field %s must equal %s but was %s.', ...
        name,mat2str(expected),text_value(actual));
end

end

function values = table_text_column(table_value,name)

column = table_value.(name);
if iscell(column)
    values = cellfun(@text_value,column,'UniformOutput',false);
elseif isstring(column)
    values = cellstr(column);
elseif ischar(column)
    values = cellstr(column);
else
    values = arrayfun(@text_value,column,'UniformOutput',false);
end

end

function value = table_scalar(table_value,index,name)

value = table_value.(name)(index,:);
if iscell(value) && isscalar(value)
    value = value{1};
end
if isstring(value) && isscalar(value)
    value = char(value);
elseif iscategorical(value) && isscalar(value)
    value = char(value);
elseif (isa(value,'datetime') || isa(value,'duration') || ...
        isa(value,'calendarDuration')) && isscalar(value)
    value = char(string(value));
end
if isnumeric(value) || islogical(value)
    if isscalar(value)
        value = double(value);
    end
end

end

function value = pysr_value(row,name,default_value)

if isfield(row,name) && ~isempty(row.(name))
    value = row.(name);
else
    value = default_value;
end
if isnumeric(value) && (~isscalar(value) || ~isfinite(value))
    value = default_value;
end
if isstring(value) && isscalar(value)
    value = char(value);
elseif iscategorical(value) && isscalar(value)
    value = char(value);
elseif (isa(value,'datetime') || isa(value,'duration') || ...
        isa(value,'calendarDuration')) && isscalar(value)
    value = char(string(value));
elseif isnumeric(value)
    value = num2str(value);
elseif ~ischar(value)
    value = default_value;
end

end

function value = struct_field(source,name,default_value)

if isstruct(source) && isfield(source,name) && ~isempty(source.(name))
    value = source.(name);
else
    value = default_value;
end

end

function value = numeric_field(source,name,default_value)

value = default_value;
if isstruct(source) && isfield(source,name) && isnumeric(source.(name)) && ...
        isscalar(source.(name)) && isreal(source.(name))
    value = double(source.(name));
end

end

function value = text_field(source,name,default_value)

value = default_value;
if isstruct(source) && isfield(source,name)
    candidate = source.(name);
    if isstring(candidate) && isscalar(candidate)
        candidate = char(candidate);
    end
    if ischar(candidate)
        value = candidate;
    end
end

end

function value = text_value(input)

if isstring(input) && isscalar(input)
    value = char(input);
elseif ischar(input)
    value = input;
elseif iscategorical(input) && isscalar(input)
    value = char(input);
elseif (isa(input,'datetime') || isa(input,'duration') || ...
        isa(input,'calendarDuration')) && isscalar(input)
    value = char(string(input));
elseif isnumeric(input) && isscalar(input)
    value = num2str(input);
elseif islogical(input) && isscalar(input)
    value = mat2str(input);
else
    value = '<unrepresentable>';
end

end

function value = format_number(number)

if isnumeric(number) && isscalar(number) && isfinite(number)
    value = sprintf('%.8g',number);
else
    value = 'N/A';
end

end

function value = format_integer(number)

if isnumeric(number) && isscalar(number) && isfinite(number)
    value = sprintf('%.0f',number);
else
    value = 'N/A';
end

end

function value = format_seconds(number)

if isnumeric(number) && isscalar(number) && isfinite(number) && number >= 0
    value = sprintf('%.3f s',number);
else
    value = 'N/A';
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

function digest = sha256_file(file_name)

fid = fopen(file_name,'rb');
if fid == -1
    error('ISYMREG:SampleHashFailed','Could not open %s.',file_name);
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

try
    engine = java.security.MessageDigest.getInstance('SHA-256');
    engine.update(uint8(bytes(:)));
    raw_digest = typecast(engine.digest(),'uint8');
    digest = lower(reshape(dec2hex(raw_digest,2).',1,[]));
catch exception
    error('ISYMREG:SampleHashFailed','SHA-256 computation failed: %s',exception.message);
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

function value = option_value(options,name,default_value)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end

end
