function exports = isymreg_export_report_data(html_file,report,datasets,advanced,report_data)

exports.available = false;
exports.message = 'Report-data export was disabled by report_data.export_data.';
exports.items = struct('label',{},'file',{},'href',{});
export_enabled = true;
if isfield(report_data,'export_data') && isnumeric(report_data.export_data) && isscalar(report_data.export_data)
    export_enabled = logical(report_data.export_data);
elseif isfield(report_data,'export_data') && islogical(report_data.export_data) && isscalar(report_data.export_data)
    export_enabled = report_data.export_data;
end
if ~export_enabled
    return;
end
[folder,base] = fileparts(html_file);
export_base = fullfile(folder,[base '_report_data']);
metrics_table = build_metrics_export_table(datasets);
sensitivity_table = build_sensitivity_export_table(advanced.sensitivity);
gene_table = build_gene_export_table(advanced.gene_contribution);
comparison_table = build_comparison_export_table(advanced.comparison);
raw_table = build_raw_export_table(advanced.raw_data);
payload.schema_version = 3;
payload.title = 'ISYMREG Symbolic Surrogate Model Validation Report';
payload.summary = report;
payload.metrics = table2struct(metrics_table);
payload.sensitivity = table2struct(sensitivity_table);
payload.gene_contributions = table2struct(gene_table);
payload.model_comparison = table2struct(comparison_table);
payload.residual_diagnostics = advanced.residuals;
payload.uncertainty = advanced.uncertainty;
payload.extrapolation = advanced.extrapolation;
payload.physical_constraints = advanced.constraints;
payload.pareto = advanced.pareto;
payload.automatic_conclusions = advanced.conclusions;
payload.raw_data.columns = advanced.raw_data.names;
payload.raw_data.partitions = advanced.raw_data.partitions;
payload.raw_data.values = advanced.raw_data.values;
if advanced.cross_validation.available
    payload.cross_validation.summary = advanced.cross_validation.summary;
    payload.cross_validation.metrics = table2struct(advanced.cross_validation.metrics);
else
    payload.cross_validation.available = false;
    payload.cross_validation.message = advanced.cross_validation.message;
end
mat_file = [export_base '.mat'];
save(mat_file,'payload');
exports = add_export_item(exports,'MATLAB report data',mat_file);
json_file = [export_base '.json'];
json_fid = fopen(json_file,'w','n','UTF-8');
if json_fid == -1
    error('ISYMREG:ReportExportFailed','Could not open %s for writing.',json_file);
end
json_cleanup = onCleanup(@() isymreg_close_file(json_fid));
fwrite(json_fid,jsonencode(payload),'char');
fclose(json_fid);
clear json_cleanup
exports = add_export_item(exports,'JSON report data',json_file);
metrics_file = fullfile(folder,[base '_metrics.csv']);
writetable(metrics_table,metrics_file);
exports = add_export_item(exports,'Performance metrics CSV',metrics_file);
if ~isempty(raw_table)
    raw_file = fullfile(folder,[base '_raw_data.csv']);
    writetable(raw_table,raw_file);
    exports = add_export_item(exports,'Original data CSV',raw_file);
end
if ~isempty(sensitivity_table)
    sensitivity_file = fullfile(folder,[base '_sensitivity.csv']);
    writetable(sensitivity_table,sensitivity_file);
    exports = add_export_item(exports,'Sensitivity CSV',sensitivity_file);
end
if ~isempty(gene_table)
    gene_file = fullfile(folder,[base '_gene_contributions.csv']);
    writetable(gene_table,gene_file);
    exports = add_export_item(exports,'Gene contributions CSV',gene_file);
end
if advanced.cross_validation.available
    cross_validation_file = fullfile(folder,[base '_cross_validation.csv']);
    writetable(advanced.cross_validation.metrics,cross_validation_file);
    exports = add_export_item(exports,'Cross-validation CSV',cross_validation_file);
end
if ~isempty(comparison_table)
    comparison_file = fullfile(folder,[base '_model_comparison.csv']);
    writetable(comparison_table,comparison_file);
    exports = add_export_item(exports,'Model comparison CSV',comparison_file);
end
exports.available = true;
exports.message = '';

end

function exports = add_export_item(exports,label,file_path)

[~,name,extension] = fileparts(file_path);
item.label = label;
item.file = file_path;
item.href = [name extension];
exports.items(end+1) = item;

end

function output = build_metrics_export_table(datasets)

partition = {datasets.title}';
sample_count = [datasets.count]';
r2 = arrayfun(@(item) item.raw_metrics.r2,datasets)';
normalised_rmse = arrayfun(@(item) item.model_metrics.rmse,datasets)';
original_rmse = arrayfun(@(item) item.raw_metrics.rmse,datasets)';
normalised_mae = arrayfun(@(item) item.model_metrics.mae,datasets)';
original_mae = arrayfun(@(item) item.raw_metrics.mae,datasets)';
original_max_error = arrayfun(@(item) item.raw_metrics.maxe,datasets)';
output = table(partition,sample_count,r2,normalised_rmse,original_rmse,normalised_mae,original_mae,original_max_error, ...
    'VariableNames',{'Partition','SampleCount','R2','NormalisedRMSE','OriginalRMSE','NormalisedMAE','OriginalMAE','OriginalMaxError'});

end

function output = build_sensitivity_export_table(sensitivity)

output = table;
if ~sensitivity.available
    return;
end
output = table(sensitivity.names(:),sensitivity.mean_absolute_effect(:),sensitivity.signed_effect(:), ...
    sensitivity.relative_percent(:),sensitivity.direction(:),'VariableNames', ...
    {'Input','MeanAbsoluteStandardisedEffect','SignedStandardisedEffect','RelativeEffectPercent','Direction'});

end

function output = build_gene_export_table(contribution)

output = table;
if ~contribution.available
    return;
end
output = table(contribution.labels(:),contribution.expressions(:),contribution.mean_absolute(:), ...
    contribution.mean_signed(:),contribution.standard_deviation(:),contribution.minimum(:), ...
    contribution.maximum(:),contribution.relative_percent(:),'VariableNames', ...
    {'Gene','Expression','MeanAbsoluteContribution','MeanSignedContribution','StandardDeviation','Minimum','Maximum','RelativeContributionPercent'});

end

function output = build_comparison_export_table(comparison)

rows = comparison.rows;
output = table({rows.name}',{rows.engine}',{rows.status}',{rows.dataset}',{rows.response}',{rows.partition}',[rows.sample_count]', ...
    [rows.r2]',[rows.original_rmse]',[rows.normalised_rmse]',[rows.model_scale_rmse]',[rows.response_range]',[rows.original_mae]',[rows.genes]', ...
    [rows.nodes]',[rows.complexity]','VariableNames',{'Model','Engine','Status','Dataset','Response','EvaluationPartition', ...
    'SampleCount','R2','OriginalRMSE','TrainingRangeNormalisedRMSE','ModelScaleRMSE','TrainingResponseRange','OriginalMAE','Genes','Nodes','Complexity'});

end

function output = build_raw_export_table(raw)

output = table;
if ~raw.available
    return;
end
variable_names = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(raw.names));
output = array2table(raw.values,'VariableNames',variable_names);
output = addvars(output,(1:size(raw.values,1))',raw.partitions,'Before',1,'NewVariableNames',{'Observation','Partition'});

end
