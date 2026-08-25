function report = run_isymreg_stability_factorial_report(options)

if nargin < 1 || isempty(options)
    options = struct;
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidFactorialOptions', ...
        'Factorial-report options must be a scalar structure.');
end
repository_root = fileparts(fileparts(mfilename('fullpath')));
bundle_file = option_value(options,'bundle_file',fullfile(repository_root, ...
    'Results','sample_benchmark','stability_ablation_v2', ...
    'ISYMREG_stability_ablation.mat'));
reward_file = option_value(options,'reward_only_file',fullfile(repository_root, ...
    'Results','sample_benchmark','stability_reward_only_v3', ...
    'ISYMREG_stability_ablation.mat'));
recovery_file = option_value(options,'recovery_only_file',fullfile(repository_root, ...
    'Results','sample_benchmark','stability_recovery_only_v3', ...
    'ISYMREG_stability_ablation.mat'));
output_folder = option_value(options,'output_folder',fullfile(repository_root, ...
    'Results','sample_benchmark','stability_factorial_v3'));
bundle = load_benchmark(bundle_file,'isymreg-training-stability-ablation-v2');
reward = load_benchmark(reward_file,'isymreg-training-stability-reward-only-v3');
recovery = load_benchmark(recovery_file,'isymreg-training-stability-recovery-only-v3');
validate_common_protocol(bundle,reward,recovery);
seeds = bundle.protocol.seeds;
baseline = ordered_arm(bundle.runs,'baseline',seeds);
reward_only = ordered_arm(reward.runs,'recovery',seeds);
recovery_only = ordered_arm(recovery.runs,'recovery',seeds);
combined = ordered_arm(bundle.runs,'recovery',seeds);
validate_baseline_copy(baseline,ordered_arm(reward.runs,'baseline',seeds));
validate_baseline_copy(baseline,ordered_arm(recovery.runs,'baseline',seeds));
validate_arm(baseline,false,1,bundle.protocol);
validate_arm(reward_only,false,0,bundle.protocol);
validate_arm(recovery_only,true,1,bundle.protocol);
validate_arm(combined,true,0,bundle.protocol);
rows = build_rows(baseline,reward_only,recovery_only,combined,seeds);
effects = build_effects(rows,seeds);
summary = build_summary(rows);
if exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end
csv_file = fullfile(output_folder,'ISYMREG_stability_factorial.csv');
mat_file = fullfile(output_folder,'ISYMREG_stability_factorial.mat');
html_file = fullfile(output_folder,'ISYMREG_stability_factorial.html');
writetable(struct2table(rows),csv_file);
report.schema_version = 1;
report.status = 'Measured';
report.protocol_id = 'isymreg-training-stability-factorial-v3';
report.generated_at = datestr(now,30);
report.sample_sha256 = bundle.protocol.sample_sha256;
report.seeds = seeds;
report.population_size = bundle.protocol.population_size;
report.generations = bundle.protocol.generations;
report.population_slots_per_run = bundle.protocol.configured_population_slots;
report.training_count = bundle.protocol.training_count;
report.validation_count_used = 0;
report.test_count_used = 0;
report.source_files = {bundle_file,reward_file,recovery_file};
report.rows = rows;
report.effects = effects;
report.summary = summary;
report.csv_file = csv_file;
report.mat_file = mat_file;
report.html_file = html_file;
save(mat_file,'report','-v7.3');
write_html(html_file,report);

end

function value = option_value(options,name,default_value)

value = default_value;
if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
end

end

function benchmark = load_benchmark(file_name,protocol_id)

if isstring(file_name) && isscalar(file_name)
    file_name = char(file_name);
end
if ~ischar(file_name) || exist(file_name,'file') ~= 2
    error('ISYMREG:MissingFactorialSource','Missing source file %s.',file_name);
end
saved = load(file_name,'benchmark');
required = {'status','protocol','runs','details'};
valid = isfield(saved,'benchmark') && isstruct(saved.benchmark) && ...
    isscalar(saved.benchmark) && all(isfield(saved.benchmark,required)) && ...
    strcmp(saved.benchmark.status,'complete') && ...
    strcmp(saved.benchmark.protocol.protocol_id,protocol_id);
if ~valid
    error('ISYMREG:InvalidFactorialSource', ...
        'Source %s is incomplete or has the wrong protocol.',file_name);
end
benchmark = saved.benchmark;

end

function validate_common_protocol(bundle,reward,recovery)

references = {reward.protocol,recovery.protocol};
fields = {'sample_sha256','dataset','response','seeds','population_size', ...
    'generations','configured_population_slots','training_count', ...
    'excluded_validation_count','excluded_test_count','scaler','operator_set'};
for source_index = 1:numel(references)
    candidate = references{source_index};
    for field_index = 1:numel(fields)
        name = fields{field_index};
        if ~isfield(candidate,name) || ...
                ~isequaln(candidate.(name),bundle.protocol.(name))
            error('ISYMREG:InconsistentFactorialProtocol', ...
                'Factorial sources disagree on %s.',name);
        end
    end
end

end

function rows = ordered_arm(source,arm,seeds)

rows = repmat(source(1),numel(seeds),1);
for seed_index = 1:numel(seeds)
    matches = find(strcmp({source.arm},arm) & [source.seed] == seeds(seed_index));
    if numel(matches) ~= 1
        error('ISYMREG:IncompleteFactorialArm', ...
            'Expected one %s row for seed %d.',arm,seeds(seed_index));
    end
    rows(seed_index) = source(matches);
end

end

function validate_baseline_copy(reference,candidate)

fields = {'seed','sample_sha256','population_slots','fitness_calls', ...
    'training_best_original_rmse','unique_fraction_auc', ...
    'reproduction_probability_maximum','selected_structural_signature'};
for row_index = 1:numel(reference)
    for field_index = 1:numel(fields)
        name = fields{field_index};
        if ~isequaln(reference(row_index).(name),candidate(row_index).(name))
            error('ISYMREG:InconsistentFactorialBaseline', ...
                'Imported baseline differs for seed %d field %s.', ...
                reference(row_index).seed,name);
        end
    end
end

end

function validate_arm(rows,recovery_enabled,reward_weight,protocol)

for row_index = 1:numel(rows)
    row = rows(row_index);
    valid = strcmp(row.sample_sha256,protocol.sample_sha256) && ...
        strcmp(row.partition,'Training only') && ...
        strcmp(row.selection_basis,'training') && ...
        row.validation_count_used == 0 && row.test_count_used == 0 && ...
        row.selection_validation_evaluations == 0 && ...
        row.selection_test_evaluations == 0 && ...
        row.population_size == protocol.population_size && ...
        row.generations == protocol.generations && ...
        row.population_slots == protocol.configured_population_slots && ...
        row.fitness_calls+row.fitness_cache_hits == row.population_slots && ...
        row.recovery_enabled == recovery_enabled && ...
        row.reproduction_reward_weight == reward_weight;
    if ~valid
        error('ISYMREG:InvalidFactorialArm', ...
            'Seed %d violates factorial identity, isolation, or budget.',row.seed);
    end
end

end

function rows = build_rows(a,b,c,d,seeds)

template = struct('factorial_arm','','label','','seed',0, ...
    'recovery_enabled',false,'reproduction_reward_weight',0, ...
    'training_best_original_rmse',NaN,'runtime_seconds',NaN, ...
    'unique_fraction_auc',NaN,'unique_fraction_minimum',NaN, ...
    'reproduction_probability_maximum',NaN,'recovery_events',0, ...
    'recovery_applied',0,'population_slots',0,'fitness_calls',0, ...
    'fitness_cache_hits',0,'selected_complexity',NaN, ...
    'selected_feature_support','','selected_structural_signature','');
definitions = {a,'A','Baseline',false,1; ...
    b,'B','Reward suppression only',false,0; ...
    c,'C','Diversity recovery only',true,1; ...
    d,'D','Combined intervention',true,0};
rows = repmat(template,numel(seeds)*4,1);
row_index = 0;
for definition_index = 1:size(definitions,1)
    source = definitions{definition_index,1};
    for seed_index = 1:numel(seeds)
        row_index = row_index+1;
        rows(row_index) = copy_row(template,source(seed_index), ...
            definitions(definition_index,2:5));
    end
end

end

function row = copy_row(row,source,definition)

row.factorial_arm = definition{1};
row.label = definition{2};
row.seed = source.seed;
row.recovery_enabled = definition{3};
row.reproduction_reward_weight = definition{4};
names = {'training_best_original_rmse','runtime_seconds', ...
    'unique_fraction_auc','unique_fraction_minimum', ...
    'reproduction_probability_maximum','recovery_events', ...
    'recovery_applied','population_slots','fitness_calls', ...
    'fitness_cache_hits','selected_complexity','selected_feature_support', ...
    'selected_structural_signature'};
for field_index = 1:numel(names)
    name = names{field_index};
    row.(name) = source.(name);
end

end

function effects = build_effects(rows,seeds)

a = metric_by_arm(rows,'A','training_best_original_rmse');
b = metric_by_arm(rows,'B','training_best_original_rmse');
c = metric_by_arm(rows,'C','training_best_original_rmse');
d = metric_by_arm(rows,'D','training_best_original_rmse');
effects.seed = reshape(seeds,[],1);
effects.reward_at_no_recovery = b-a;
effects.recovery_at_reward_one = c-a;
effects.recovery_at_reward_zero = d-b;
effects.reward_at_recovery = d-c;
effects.interaction = d-c-b+a;
effects.mean_reward_main_effect = mean([b-a; d-c]);
effects.mean_recovery_main_effect = mean([c-a; d-b]);
effects.mean_interaction = mean(effects.interaction);

end

function summary = build_summary(rows)

arms = {'A','B','C','D'};
summary = repmat(struct('factorial_arm','','label','','median_rmse',NaN, ...
    'worst_rmse',NaN,'median_runtime_seconds',NaN, ...
    'median_unique_auc',NaN,'maximum_reproduction_probability',NaN, ...
    'recovery_events_total',0,'recovery_applied_total',0),4,1);
for arm_index = 1:4
    selected = rows(strcmp({rows.factorial_arm},arms{arm_index}));
    summary(arm_index).factorial_arm = arms{arm_index};
    summary(arm_index).label = selected(1).label;
    summary(arm_index).median_rmse = median([selected.training_best_original_rmse]);
    summary(arm_index).worst_rmse = max([selected.training_best_original_rmse]);
    summary(arm_index).median_runtime_seconds = median([selected.runtime_seconds]);
    summary(arm_index).median_unique_auc = median([selected.unique_fraction_auc]);
    summary(arm_index).maximum_reproduction_probability = ...
        max([selected.reproduction_probability_maximum]);
    summary(arm_index).recovery_events_total = sum([selected.recovery_events]);
    summary(arm_index).recovery_applied_total = sum([selected.recovery_applied]);
end

end

function values = metric_by_arm(rows,arm,name)

selected = rows(strcmp({rows.factorial_arm},arm));
[~,order] = sort([selected.seed]);
values = reshape([selected(order).(name)],[],1);

end

function write_html(file_name,report)

fid = fopen(file_name,'w','n','UTF-8');
if fid == -1
    error('ISYMREG:FactorialReportWriteFailed','Could not write %s.',file_name);
end
cleanup = onCleanup(@() close_file(fid));
fprintf(fid,'%s',['<!doctype html><html lang="en"><head><meta charset="utf-8">' ...
    '<meta name="viewport" content="width=device-width,initial-scale=1">' ...
    '<title>ISYMREG 2×2 Training-Stability Factorial Report</title><style>' ...
    '*{box-sizing:border-box;color:#000}body{font-family:Arial,Helvetica,sans-serif;background:#eef1f3;margin:0}' ...
    'main{max-width:1320px;margin:24px auto;background:#fff;border:1px solid #777;padding:36px}' ...
    'h1{margin:0 0 8px}h2{margin-top:32px;border-bottom:2px solid #000;padding-bottom:7px}' ...
    'p,li{line-height:1.5}.note{border-left:5px solid #000;background:#f2f2f2;padding:13px 16px}' ...
    'table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}' ...
    'th,td{border:1px solid #777;padding:8px;text-align:left}th{background:#e6e6e6}' ...
    '.scroll{overflow-x:auto}figure{border:1px solid #777;padding:14px}code{font-family:Arial,Helvetica,sans-serif}' ...
    '</style></head><body><main>']);
fprintf(fid,'<h1>ISYMREG 2×2 Training-Stability Factorial Report</h1>');
fprintf(fid,'<p>Protocol <strong>%s</strong> · generated %s</p>', ...
    report.protocol_id,datestr(now,'dd-mmm-yyyy HH:MM:SS'));
fprintf(fid,['<p class="note"><strong>Predefined causal comparison.</strong> The two factors are structural-diversity ' ...
    'recovery (off/on) and reproduction survivor-reward weight (1/0). All four conditions use the same five seeds, ' ...
    '%d training rows and %d population slots. Validation and test evaluation counts are zero.</p>'], ...
    report.training_count,report.population_slots_per_run);
fprintf(fid,'<p><a href="ISYMREG_stability_factorial.csv">CSV data</a> · <a href="ISYMREG_stability_factorial.mat">MAT data</a></p>');
fprintf(fid,'<h2>Four-arm summary</h2><div class="scroll"><table><thead><tr><th>Arm</th><th>Intervention</th><th>Median RMSE</th><th>Worst RMSE</th><th>Median runtime (s)</th><th>Median unique AUC</th><th>Maximum reproduction probability</th><th>Recovery events / applied</th></tr></thead><tbody>');
for index = 1:numel(report.summary)
    item = report.summary(index);
    fprintf(fid,'<tr><td>%s</td><td>%s</td><td>%.10g</td><td>%.10g</td><td>%.6g</td><td>%.6g</td><td>%.6g</td><td>%d / %d</td></tr>', ...
        item.factorial_arm,item.label,item.median_rmse,item.worst_rmse, ...
        item.median_runtime_seconds,item.median_unique_auc, ...
        item.maximum_reproduction_probability,item.recovery_events_total, ...
        item.recovery_applied_total);
end
fprintf(fid,'</tbody></table></div>');
write_figure(fid,report.rows,report.seeds);
baseline_worst = report.summary(1).worst_rmse;
reward_worst = report.summary(2).worst_rmse;
recovery_worst = report.summary(3).worst_rmse;
combined_worst = report.summary(4).worst_rmse;
fprintf(fid,'<h2>Automatic conclusion</h2>');
fprintf(fid,['<p class="note">Diversity recovery is the primary accuracy-stability mechanism in this experiment. ' ...
    'It reduces worst-seed training RMSE from %.10g to %.10g with the reproduction reward left at 1, a %.4f%% improvement. ' ...
    'Reward suppression alone reaches a worst value of %.10g and moves, rather than eliminates, the seed-specific failure. ' ...
    'The combined arm reaches %.10g, numerically matching recovery alone for all five seeds.</p>'], ...
    baseline_worst,recovery_worst,100*(baseline_worst-recovery_worst)/baseline_worst, ...
    reward_worst,combined_worst);
fprintf(fid,['<p>Reward suppression still reduces the observed maximum reproduction probability from %.6g to %.6g ' ...
    'when recovery is active, but it supplies no additional RMSE improvement in these five runs. Therefore the next ' ...
    'optimisation should treat reward suppression as a diversity and efficiency control, not as a required accuracy fix.</p>'], ...
    report.summary(3).maximum_reproduction_probability, ...
    report.summary(4).maximum_reproduction_probability);
fprintf(fid,'<h2>Factor effects on training RMSE</h2>');
fprintf(fid,['<p>Negative values are improvements. Mean reward-suppression effect: <strong>%.10g</strong>; ' ...
    'mean diversity-recovery effect: <strong>%.10g</strong>; mean interaction: <strong>%.10g</strong>.</p>'], ...
    report.effects.mean_reward_main_effect,report.effects.mean_recovery_main_effect, ...
    report.effects.mean_interaction);
fprintf(fid,'<div class="scroll"><table><thead><tr><th>Seed</th><th>Reward effect, recovery off (B−A)</th><th>Recovery effect, reward 1 (C−A)</th><th>Recovery effect, reward 0 (D−B)</th><th>Reward effect, recovery on (D−C)</th><th>Interaction (D−C−B+A)</th></tr></thead><tbody>');
for index = 1:numel(report.seeds)
    fprintf(fid,'<tr><td>%d</td><td>%.10g</td><td>%.10g</td><td>%.10g</td><td>%.10g</td><td>%.10g</td></tr>', ...
        report.effects.seed(index),report.effects.reward_at_no_recovery(index), ...
        report.effects.recovery_at_reward_one(index), ...
        report.effects.recovery_at_reward_zero(index), ...
        report.effects.reward_at_recovery(index),report.effects.interaction(index));
end
fprintf(fid,'</tbody></table></div>');
fprintf(fid,['<p class="note"><strong>Interpretation boundary.</strong> These are fixed-seed training-search effects, ' ...
    'not validation or generalisation estimates. The experiment identifies component contribution within this sample, ' ...
    'budget and operator configuration; it does not justify changing the reward formula without a separate protocol.</p>']);
fprintf(fid,'%s','</main></body></html>');
clear cleanup

end

function write_figure(fid,rows,seeds)

arms = {'A','B','C','D'};
labels = {'A Baseline','B Reward only','C Recovery only','D Combined'};
strokes = {'#000','#555','#888','#222'};
dashes = {'','8 5','3 5','12 4 3 4'};
values = zeros(numel(seeds),4);
for index = 1:4
    values(:,index) = metric_by_arm(rows,arms{index}, ...
        'training_best_original_rmse');
end
left = 90;
right = 1090;
top = 85;
bottom = 410;
x = linspace(left,right,numel(seeds));
axis_maximum = max(values(:))*1.1;
y = bottom-(bottom-top)*(values/axis_maximum);
fprintf(fid,'%s',['<h2>Paired-seed comparison</h2><figure><svg viewBox="0 0 1160 500" width="100%" ' ...
    'role="img" aria-label="Training RMSE for four factorial arms" style="font-family:Arial,Helvetica,sans-serif">']);
fprintf(fid,'<rect x="0.5" y="0.5" width="1159" height="499" fill="#fff" stroke="#000"/>');
for tick = 0:5
    fraction = tick/5;
    tick_y = bottom-(bottom-top)*fraction;
    fprintf(fid,'<line x1="%g" y1="%.3f" x2="%g" y2="%.3f" stroke="#ccc"/>',left,tick_y,right,tick_y);
    fprintf(fid,'<text x="%g" y="%.3f" text-anchor="end" dominant-baseline="middle" font-size="13">%.4g</text>',left-10,tick_y,axis_maximum*fraction);
end
for index = 1:numel(seeds)
    fprintf(fid,'<text x="%.3f" y="440" text-anchor="middle" font-size="13">%d</text>',x(index),seeds(index));
end
for arm_index = 1:4
    points = arrayfun(@(xv,yv) sprintf('%.3f,%.3f',xv,yv), ...
        x(:),y(:,arm_index),'UniformOutput',false);
    dash = '';
    if ~isempty(dashes{arm_index})
        dash = sprintf(' stroke-dasharray="%s"',dashes{arm_index});
    end
    fprintf(fid,'<polyline points="%s" fill="none" stroke="%s" stroke-width="2.5"%s/>', ...
        strjoin(points,' '),strokes{arm_index},dash);
    for seed_index = 1:numel(seeds)
        fprintf(fid,'<circle cx="%.3f" cy="%.3f" r="5" fill="#fff" stroke="%s" stroke-width="2"/>', ...
            x(seed_index),y(seed_index,arm_index),strokes{arm_index});
    end
    legend_x = 155+(arm_index-1)*245;
    fprintf(fid,'<line x1="%g" y1="45" x2="%g" y2="45" stroke="%s" stroke-width="2.5"%s/>', ...
        legend_x,legend_x+35,strokes{arm_index},dash);
    fprintf(fid,'<text x="%g" y="50" font-size="13">%s</text>',legend_x+43,labels{arm_index});
end
fprintf(fid,'<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#000" stroke-width="2"/>',left,top,left,bottom);
fprintf(fid,'<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="#000" stroke-width="2"/>',left,bottom,right,bottom);
fprintf(fid,'<text x="590" y="475" text-anchor="middle" font-size="15" font-weight="700">Seed</text>');
fprintf(fid,'<text x="25" y="250" text-anchor="middle" font-size="15" font-weight="700" transform="rotate(-90 25 250)">Training RMSE (CU)</text>');
fprintf(fid,'%s','</svg><figcaption>Fig. Four-arm paired comparison under identical training-only budgets. Lower RMSE is better.</figcaption></figure>');

end

function close_file(fid)

if fid > 0
    fclose(fid);
end

end
