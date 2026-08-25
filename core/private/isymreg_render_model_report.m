function isymreg_render_model_report(fid,isr,model,datasets,report,advanced)

write_lines(fid,{'<!DOCTYPE html>','<html lang="en">','<head>', ...
    '<meta charset="utf-8">','<meta name="viewport" content="width=device-width, initial-scale=1">', ...
    '<meta name="description" content="ISYMREG symbolic regression model validation report">', ...
    ['<title>ISYMREG Symbolic Surrogate Model Validation Report · ' html_escape(report.display_name) '</title>']});
write_report_styles(fid);
write_lines(fid,{'</head>','<body>','<div class="page-shell">'});
write_report_header(fid,report);
write_lines(fid,{'<main>','<section id="overview" class="section">'});
write_overview(fid,model,datasets,report,advanced);
write_lines(fid,{'</section>','<section id="performance" class="section">'});
write_performance(fid,datasets,report);
write_lines(fid,{'</section>','<section id="model" class="section">'});
write_model_section(fid,isr,model,report);
write_lines(fid,{'</section>','<section id="diagnostics" class="section">'});
write_diagnostics(fid,datasets,report);
write_lines(fid,{'</section>','<section id="validation" class="section">'});
write_validation_section(fid,isr,datasets,report,advanced);
write_lines(fid,{'</section>','<section id="explainability" class="section">'});
write_explainability_section(fid,advanced);
write_lines(fid,{'</section>','<section id="comparison" class="section">'});
write_comparison_section(fid,advanced.comparison);
write_lines(fid,{'</section>','<section id="raw-data" class="section">'});
write_raw_data_section(fid,advanced.raw_data,advanced.exports);
write_lines(fid,{'</section>','<section id="details" class="section">'});
write_details(fid,isr,model,report);
write_lines(fid,{'</section>','</main>'});
fprintf(fid,'<footer>Generated locally by ISYMREG on %s. This self-contained report requires no network connection.</footer>\n',html_escape(report.generated));
write_lines(fid,{'</div>','</body>','</html>'});

end

function write_report_header(fid,report)

write_lines(fid,{'<header class="hero">','<div class="hero-top">','<div>', ...
    '<div class="eyebrow">ISYMREG · SYMBOLIC REGRESSION</div>', ...
    '<h1>ISYMREG Symbolic Surrogate Model Validation Report</h1>', ...
    ['<p class="hero-subtitle">Report ID: ' html_escape(report.display_name) ' · ' html_escape(report.dataset_name) ' · ' html_escape(report.selector) '</p>'], ...
    '</div>','<div class="actions screen-only">', ...
    '<button type="button" onclick="window.print()">Print / Save PDF</button>', ...
    ['<span class="status ' report.status_class '"><span></span>' html_escape(report.status) '</span>'], ...
    '</div>','</div>', ...
    '<nav class="section-nav screen-only">', ...
    '<a href="#overview">Overview</a><a href="#performance">Performance</a><a href="#model">Model</a><a href="#diagnostics">Diagnostics</a><a href="#validation">Validation</a><a href="#explainability">Explainability</a><a href="#comparison">Comparison</a><a href="#raw-data">Data export</a><a href="#details">Run details</a>', ...
    '</nav>','</header>'});

end

function write_overview(fid,model,datasets,report,advanced)

primary = datasets(report.primary_index);
write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">01</div><h2>Executive overview</h2></div>', ...
    '<p>The headline result, model size, and validation context at a glance.</p>','</div>', ...
    '<div class="summary-panel">', ...
    ['<div><span class="summary-label">Assessment</span><p>' html_escape(report.summary) '</p></div>'], ...
    ['<span class="status ' report.status_class '"><span></span>' html_escape(report.status) '</span>'], ...
    '</div>','<div class="kpi-grid">'});
write_kpi(fid,[primary.title ' R²'],isymreg_report_format_number(report.primary_r2),'Coefficient of determination','accent-blue');
write_kpi(fid,[primary.title ' RMSE'],isymreg_report_format_number(report.primary_raw_rmse),'Original response scale','accent-cyan');
write_kpi(fid,'Normalised RMSE',isymreg_report_format_number(report.primary_model_rmse),'Model training scale','accent-violet');
write_kpi(fid,'Genes',int2str(model.genes.num_genes),sprintf('%d total nodes',model.numNodes),'accent-orange');
write_kpi(fid,'Complexity',int2str(model.expComplexity),sprintf('Maximum depth %d',model.maxDepth),'accent-green');
write_kpi(fid,'Generalisation gap',format_signed(report.generalization_gap),'RMSE versus training','accent-slate');
write_lines(fid,{'</div>','<div class="context-strip">', ...
    ['<div><span>Response</span><strong>' html_escape(report.output_name) '</strong></div>'], ...
    ['<div><span>Evaluation set</span><strong>' html_escape(primary.title) ' · ' int2str(primary.count) ' samples</strong></div>'], ...
    ['<div><span>Generated</span><strong>' html_escape(report.generated) '</strong></div>'], ...
    '</div>','<article class="card wide automatic-findings">', ...
    '<div class="card-heading"><div><span class="card-kicker">AUTOMATED FINDINGS</span><h3>Evidence-based conclusions</h3></div>', ...
    ['<span class="pill">' html_escape(advanced.conclusions.model_size) '</span></div>'], ...
    '<div class="finding-list">'});
for finding_index = 1:numel(advanced.conclusions.items)
    finding = advanced.conclusions.items(finding_index);
    fprintf(fid,'<div class="finding finding-%s"><span>%s</span><p><strong>%s.</strong> %s</p></div>\n', ...
        html_escape(finding.level),html_escape(upper(finding.level)),html_escape(finding.title),html_escape(finding.text));
end
fprintf(fid,'</div><p class="table-note">%s</p></article>\n',html_escape(advanced.conclusions.disclaimer));

end

function write_kpi(fid,label,value,note,accent)

fprintf(fid,'<article class="kpi %s"><span>%s</span><strong>%s</strong><small>%s</small></article>\n', ...
    accent,html_escape(label),html_escape(value),html_escape(note));

end

function write_performance(fid,datasets,report)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">02</div><h2>Performance</h2></div>', ...
    '<p>Comparable metrics for every available data partition, shown on both analysis scales.</p>','</div>', ...
    '<article class="card wide"><div class="card-heading"><div><span class="card-kicker">METRIC MATRIX</span><h3>Training, validation, and test results</h3></div>', ...
    '<div class="legend-inline"><span><i class="dot model-dot"></i>Normalised</span><span><i class="dot raw-dot"></i>Original</span></div></div>', ...
    '<div class="table-wrap"><table class="metric-table"><thead><tr><th>Partition</th><th>Samples</th><th>R²</th><th>RMSE<br><small>normalised</small></th><th>RMSE<br><small>original</small></th><th>MAE<br><small>normalised</small></th><th>MAE<br><small>original</small></th><th>Max error<br><small>original</small></th></tr></thead><tbody>'});
for index = 1:numel(datasets)
    data = datasets(index);
    if data.available
        fprintf(fid,['<tr><td><span class="partition"><i style="background:%s"></i>%s</span></td><td>%d</td>' ...
            '<td>%s</td><td>%s</td><td class="raw-value">%s</td><td>%s</td><td class="raw-value">%s</td><td class="raw-value">%s</td></tr>\n'], ...
            data.color,html_escape(data.title),data.count,isymreg_report_format_number(data.raw_metrics.r2), ...
            isymreg_report_format_number(data.model_metrics.rmse),isymreg_report_format_number(data.raw_metrics.rmse), ...
            isymreg_report_format_number(data.model_metrics.mae),isymreg_report_format_number(data.raw_metrics.mae),isymreg_report_format_number(data.raw_metrics.maxe));
    else
        fprintf(fid,'<tr class="unavailable"><td><span class="partition"><i style="background:%s"></i>%s</span></td><td colspan="7">%s</td></tr>\n', ...
            data.color,html_escape(data.title),html_escape(data.warning));
    end
end
write_lines(fid,{'</tbody></table></div>', ...
    '<p class="table-note">R² is invariant under linear response scaling. Error metrics are reported separately because their magnitude changes with the response scale.</p>', ...
    '</article>','<div class="report-grid two-col">','<article class="card">', ...
    '<div class="card-heading"><div><span class="card-kicker">SCALE MAP</span><h3>Response transformation</h3></div></div>'});
if report.scaled
    fprintf(fid,'<div class="formula compact">y<sub>original</sub> = %s × y<sub>normalised</sub> %s</div>\n', ...
        isymreg_report_format_number(report.response_scale),format_offset(report.response_offset));
    fprintf(fid,'<p>The training scaler is inverted before original-scale metrics are calculated for <strong>%s</strong>.</p>\n',html_escape(report.output_name));
else
    write_lines(fid,{'<div class="formula compact">y<sub>original</sub> = y<sub>model</sub></div>', ...
        '<p>No response scaler is stored, so the normalised and original columns use the same values.</p>'});
end
write_lines(fid,{'</article>','<article class="card">','<div class="card-heading"><div><span class="card-kicker">INTERPRETATION</span><h3>Reading the metrics</h3></div></div>', ...
    '<ul class="definition-list"><li><strong>R²</strong><span>Explained variation; values closer to 1 indicate a stronger fit.</span></li><li><strong>RMSE</strong><span>Penalises larger residuals and is the headline error measure.</span></li><li><strong>MAE</strong><span>Typical absolute deviation in the selected scale.</span></li><li><strong>Max error</strong><span>Largest observed absolute residual.</span></li></ul>', ...
    '</article>','</div>'});

end

function write_model_section(fid,isr,model,report)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">03</div><h2>Symbolic model</h2></div>', ...
    '<p>The equation, linear gene contributions, and expression-tree structure.</p>','</div>', ...
    '<article class="card wide equation-card"><div class="card-heading"><div><span class="card-kicker">MODEL EQUATION</span><h3>Interpretable surrogate</h3></div>', ...
    ['<span class="pill">Output · ' html_escape(report.output_name) '</span></div>'], ...
    ['<div class="formula">' model_equation(isr,model) '</div>'], ...
    '<p class="table-note">The equation is displayed on the model training scale. Use the response transformation above to recover the original output scale.</p>', ...
    '</article>','<div class="report-grid two-col">','<article class="card">', ...
    '<div class="card-heading"><div><span class="card-kicker">LINEAR CONTRIBUTIONS</span><h3>Gene weights</h3></div></div>', ...
    gene_weights_svg(model.genes.geneWeights),'</article>','<article class="card">', ...
    '<div class="card-heading"><div><span class="card-kicker">MODEL PROFILE</span><h3>Structural properties</h3></div></div>', ...
    '<div class="property-grid">'});
write_property(fid,'Genes',int2str(model.genes.num_genes));
write_property(fid,'Nodes',int2str(model.numNodes));
write_property(fid,'Expressional complexity',int2str(model.expComplexity));
write_property(fid,'Maximum depth',int2str(model.maxDepth));
write_property(fid,'Inputs used',int2str(model.numInputs));
write_property(fid,'Input names',join_cell(model.inputs,', '));
write_lines(fid,{'</div>','</article>','</div>','<div class="gene-grid">'});
for gene_index = 1:model.genes.num_genes
    fprintf(fid,'<article class="card gene-card"><div class="card-heading"><div><span class="card-kicker">GENE %d</span><h3>Expression term</h3></div><span class="pill">weight %s</span></div>\n', ...
        gene_index,isymreg_report_format_number(model.genes.geneWeights(gene_index+1)));
    fprintf(fid,'<div class="gene-expression">%s</div>\n',gene_equation(isr,model,gene_index));
    fprintf(fid,'%s\n',tree_svg(isr,model.genes.geneStrs{gene_index}));
    write_lines(fid,{'</article>'});
end
write_lines(fid,{'</div>'});

end

function write_property(fid,label,value)

fprintf(fid,'<div><span>%s</span><strong>%s</strong></div>\n',html_escape(label),html_escape(value));

end

function formula = model_equation(isr,model)

output = html_escape(model.output);
if isr.info.toolbox.symbolic() && isfield(model,'sym') && ~isempty(model.sym)
    formula = [output ' = ' isymreg_html_equation(isr,model.sym,6)];
else
    formula = [output ' = ' encoded_linear_model(model)];
end

end

function formula = encoded_linear_model(model)

weights = model.genes.geneWeights(:);
terms = cell(1,model.genes.num_genes+1);
terms{1} = html_escape(isymreg_report_format_number(weights(1)));
for index = 1:model.genes.num_genes
    terms{index+1} = [' + (' html_escape(isymreg_report_format_number(weights(index+1))) ') · <code>' ...
        html_escape(model.genes.geneStrs{index}) '</code>'];
end
formula = [terms{:}];

end

function formula = gene_equation(isr,model,index)

if isr.info.toolbox.symbolic() && isfield(model.genes,'geneSyms') && numel(model.genes.geneSyms) >= index + 1
    formula = isymreg_html_equation(isr,model.genes.geneSyms{index+1},6);
else
    formula = ['<code>' html_escape(model.genes.geneStrs{index}) '</code>'];
end

end

function write_diagnostics(fid,datasets,report)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">04</div><h2>Diagnostics</h2></div>', ...
    '<p>Static vector charts remain sharp in the browser and in exported PDF files.</p>','</div>', ...
    '<div class="report-grid two-col">','<article class="card wide-on-small">', ...
    '<div class="card-heading"><div><span class="card-kicker">CALIBRATION</span><h3>Predicted versus actual</h3></div><span class="pill">Original scale</span></div>', ...
    scatter_svg(datasets,report.output_name),'</article>','<article class="card wide-on-small">', ...
    '<div class="card-heading"><div><span class="card-kicker">RESIDUAL CHECK</span><h3>Absolute error by partition</h3></div><span class="pill">Original scale</span></div>', ...
    residual_svg(datasets),'</article>','</div>','<div class="prediction-grid">'});
for index = 1:numel(datasets)
    if datasets(index).available
        fprintf(fid,'<article class="card"><div class="card-heading"><div><span class="card-kicker">%s SET</span><h3>Observed sequence</h3></div><span class="pill">n = %d</span></div>%s</article>\n', ...
            upper(datasets(index).title),datasets(index).count,prediction_svg(datasets(index),report.output_name));
    end
end
write_lines(fid,{'</div>'});

end

function write_validation_section(fid,~,datasets,report,advanced)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">05</div><h2>Validation and risk checks</h2></div>', ...
    '<p>Residual behaviour, resampling evidence, uncertainty, applicability domain, physical limits, and the accuracy–complexity trade-off.</p>','</div>', ...
    '<div class="report-grid two-col">'});
write_residual_panel(fid,datasets,advanced.residuals,report.output_name);
write_cross_validation_panel(fid,advanced.cross_validation);
write_uncertainty_panel(fid,advanced.uncertainty,report.output_name);
write_extrapolation_panel(fid,advanced.extrapolation);
write_constraint_panel(fid,advanced.constraints,report.output_name);
write_pareto_panel(fid,advanced.pareto);
write_lines(fid,{'</div>'});

end

function write_explainability_section(fid,advanced)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">06</div><h2>Explainability</h2></div>', ...
    '<p>Input sensitivity and realised gene activity on the original response scale.</p>','</div>', ...
    '<div class="report-grid two-col">'});
write_sensitivity_panel(fid,advanced.sensitivity);
write_gene_contribution_panel(fid,advanced.gene_contribution);
write_lines(fid,{'</div>'});

end

function write_sensitivity_panel(fid,sensitivity)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">SENSITIVITY ANALYSIS</span><h3>Standardised local input effects</h3></div><span class="pill">Training domain</span></div>'});
if ~sensitivity.available
    write_empty_panel(fid,sensitivity.message);
    write_lines(fid,{'</article>'});
    return;
end
fprintf(fid,'%s\n',sensitivity_svg(sensitivity));
[~,order] = sort(sensitivity.relative_percent,'descend');
write_lines(fid,{'<div class="table-wrap compact-table"><table><thead><tr><th>Rank</th><th>Input</th><th>Mean absolute effect</th><th>Signed effect</th><th>Relative effect</th><th>Direction</th></tr></thead><tbody>'});
for rank_index = 1:numel(order)
    input_index = order(rank_index);
    fprintf(fid,'<tr><td>%d</td><td>%s</td><td>%s</td><td>%s</td><td>%s%%</td><td>%s</td></tr>\n', ...
        rank_index,html_escape(sensitivity.names{input_index}),isymreg_report_format_number(sensitivity.mean_absolute_effect(input_index)), ...
        format_signed(sensitivity.signed_effect(input_index)),isymreg_report_format_number(sensitivity.relative_percent(input_index)), ...
        html_escape(sensitivity.direction{input_index}));
end
write_lines(fid,{'</tbody></table></div>', ...
    '<p class="table-note">Central finite differences are evaluated at stored training inputs. Derivatives are multiplied by each input training range and divided by the training-output range; relative effects sum to 100% when at least one effect is non-zero.</p>', ...
    '</article>'});

end

function write_gene_contribution_panel(fid,contribution)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">GENE CONTRIBUTION</span><h3>Realised symbolic-term activity</h3></div><span class="pill">Original response scale</span></div>'});
if ~contribution.available
    write_empty_panel(fid,contribution.message);
    write_lines(fid,{'</article>'});
    return;
end
write_lines(fid,{'<div class="mini-metrics">'});
write_mini_metric(fid,'Rows evaluated',int2str(contribution.sample_count));
write_mini_metric(fid,'Bias contribution',isymreg_report_format_number(contribution.bias));
write_mini_metric(fid,'Genes evaluated',int2str(numel(contribution.labels)));
write_mini_metric(fid,'Contribution scale','Original response');
write_lines(fid,{'</div>'});
fprintf(fid,'%s\n',gene_contribution_svg(contribution));
[~,order] = sort(contribution.relative_percent,'descend');
write_lines(fid,{'<div class="table-wrap compact-table"><table><thead><tr><th>Rank</th><th>Gene</th><th>Expression</th><th>Mean absolute</th><th>Mean signed</th><th>SD</th><th>Range</th><th>Share</th></tr></thead><tbody>'});
for rank_index = 1:numel(order)
    gene_index = order(rank_index);
    range_text = [isymreg_report_format_number(contribution.minimum(gene_index)) ' to ' isymreg_report_format_number(contribution.maximum(gene_index))];
    fprintf(fid,'<tr><td>%d</td><td>%s</td><td class="expression-cell">%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s%%</td></tr>\n', ...
        rank_index,html_escape(contribution.labels{gene_index}),html_escape(truncate_text(contribution.expressions{gene_index},70)), ...
        isymreg_report_format_number(contribution.mean_absolute(gene_index)),format_signed(contribution.mean_signed(gene_index)), ...
        isymreg_report_format_number(contribution.standard_deviation(gene_index)),html_escape(range_text),isymreg_report_format_number(contribution.relative_percent(gene_index)));
end
write_lines(fid,{'</tbody></table></div>', ...
    '<p class="table-note">A gene contribution is its evaluated output multiplied by its fitted linear coefficient. Shares use mean absolute contributions, so they describe activity magnitude even when positive and negative terms cancel.</p>', ...
    '</article>'});

end

function write_comparison_section(fid,comparison)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">07</div><h2>Surrogate model comparison</h2></div>', ...
    '<p>A common metric matrix for the selected model, ensemble members, and optional external symbolic-regression engines.</p>','</div>', ...
    '<article class="card wide"><div class="card-heading"><div><span class="card-kicker">HORIZONTAL COMPARISON</span><h3>Accuracy and structural cost</h3></div>', ...
    ['<span class="pill">' int2str(numel(comparison.rows)) ' models</span></div>']});
if comparison.available
    fprintf(fid,'%s\n',comparison_svg(comparison));
else
    write_empty_panel(fid,comparison.message);
end
write_lines(fid,{'<div class="table-wrap compact-table comparison-table"><table><thead><tr><th>Model</th><th>Engine</th><th>Status</th><th>Dataset</th><th>Response</th><th>Evaluation</th><th>n</th><th>R²</th><th>RMSE original</th><th>RMSE / training range</th><th>Genes</th><th>Nodes</th><th>Complexity</th></tr></thead><tbody>'});
for row_index = 1:numel(comparison.rows)
    row = comparison.rows(row_index);
    row_class = '';
    if comparison.available && row_index == comparison.best_index
        row_class = ' class="best-row"';
    end
    fprintf(fid,['<tr%s><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>' ...
        '<td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>\n'], ...
        row_class,html_escape(row.name),html_escape(row.engine),html_escape(row.status),html_escape(row.dataset), ...
        html_escape(row.response),html_escape(row.partition),format_integer_or_na(row.sample_count), ...
        isymreg_report_format_number(row.r2),isymreg_report_format_number(row.original_rmse),isymreg_report_format_number(row.normalised_rmse), ...
        format_integer_or_na(row.genes),format_integer_or_na(row.nodes),format_integer_or_na(row.complexity));
end
write_lines(fid,{'</tbody></table></div>', ...
    '<p class="table-note">The highlighted row has the lowest original RMSE divided by its training-response range. This dimensionless measure supports cross-response screening, but scientific ranking still requires compatible datasets, partitions, objectives, and validation protocols.</p>'});
if ~isempty(comparison.skipped)
    fprintf(fid,'<p class="table-note">Skipped entries: %s</p>\n',html_escape(join_cell(comparison.skipped,' · ')));
end
write_lines(fid,{'</article>'});

end

function write_residual_panel(fid,datasets,residuals,output_name)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">RESIDUAL DIAGNOSTICS</span><h3>Residuals versus prediction</h3></div><span class="pill">Actual − predicted</span></div>'});
if ~residuals.available
    write_empty_panel(fid,'No complete residual series is available.');
    write_lines(fid,{'</article>'});
    return;
end
fprintf(fid,'%s\n',residual_scatter_svg(datasets,output_name));
write_lines(fid,{'<div class="mini-metrics">'});
write_mini_metric(fid,'Mean residual',isymreg_report_format_number(residuals.mean));
write_mini_metric(fid,'Residual SD',isymreg_report_format_number(residuals.std));
write_mini_metric(fid,'Median residual',isymreg_report_format_number(residuals.median));
write_mini_metric(fid,'Lag-1 correlation',isymreg_report_format_number(residuals.lag_one));
write_lines(fid,{'</div>','<div class="table-wrap compact-table"><table><thead><tr><th>Partition</th><th>n</th><th>Mean</th><th>Median</th><th>Standard deviation</th></tr></thead><tbody>'});
for index = 1:numel(residuals.by_partition)
    item = residuals.by_partition(index);
    if item.available
        fprintf(fid,'<tr><td>%s</td><td>%d</td><td>%s</td><td>%s</td><td>%s</td></tr>\n', ...
            html_escape(item.title),item.count,isymreg_report_format_number(item.mean),isymreg_report_format_number(item.median),isymreg_report_format_number(item.std));
    end
end
write_lines(fid,{'</tbody></table></div>','</article>'});

end

function write_cross_validation_panel(fid,cross_validation)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">CROSS-VALIDATION</span><h3>Repeated fold performance</h3></div></div>'});
if ~cross_validation.available
    write_empty_panel(fid,cross_validation.message);
    write_lines(fid,{'</article>'});
    return;
end
metrics = cross_validation.metrics;
write_lines(fid,{'<div class="mini-metrics">'});
write_mini_metric(fid,'Mean test RMSE',isymreg_report_format_number(cross_validation.summary.mean_test_rmse));
write_mini_metric(fid,'Test RMSE SD',isymreg_report_format_number(cross_validation.summary.std_test_rmse));
write_mini_metric(fid,'Mean test R²',isymreg_report_format_number(cross_validation.summary.mean_test_r2));
write_mini_metric(fid,'Test R² SD',isymreg_report_format_number(cross_validation.summary.std_test_r2));
write_lines(fid,{'</div>'});
fprintf(fid,'%s\n',cross_validation_svg(metrics));
write_lines(fid,{'<div class="table-wrap compact-table"><table><thead><tr><th>Repeat</th><th>Fold</th><th>Seed</th><th>Train RMSE</th><th>Validation RMSE</th><th>Test RMSE</th><th>Test R²</th></tr></thead><tbody>'});
for row = 1:height(metrics)
    fprintf(fid,'<tr><td>%d</td><td>%d</td><td>%d</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>\n', ...
        metrics.Repeat(row),metrics.Fold(row),metrics.Seed(row),isymreg_report_format_number(metrics.TrainRMSE(row)), ...
        isymreg_report_format_number(metrics.ValidationRMSE(row)),isymreg_report_format_number(metrics.TestRMSE(row)),isymreg_report_format_number(metrics.TestR2(row)));
end
write_lines(fid,{'</tbody></table></div>','</article>'});

end

function write_uncertainty_panel(fid,uncertainty,output_name)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">UNCERTAINTY INTERVAL</span><h3>Ensemble prediction range</h3></div></div>'});
if ~uncertainty.available
    write_empty_panel(fid,uncertainty.message);
    write_lines(fid,{'</article>'});
    return;
end
fprintf(fid,'<div class="mini-metrics">');
write_mini_metric(fid,'Confidence',sprintf('%.1f%%',uncertainty.confidence*100));
write_mini_metric(fid,'Ensemble members',int2str(uncertainty.member_count));
write_mini_metric(fid,'Mean interval width',isymreg_report_format_number(mean(uncertainty.upper-uncertainty.lower)));
write_mini_metric(fid,'Maximum interval width',isymreg_report_format_number(max(uncertainty.upper-uncertainty.lower)));
write_lines(fid,{'</div>'});
fprintf(fid,'%s\n',uncertainty_svg(uncertainty,output_name));
write_lines(fid,{'<p class="table-note">Intervals are empirical quantiles across independently trained symbolic models; they describe ensemble spread rather than a formal prediction guarantee.</p>','</article>'});

end

function write_extrapolation_panel(fid,extrapolation)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">DATA DISTRIBUTION</span><h3>Training range and extrapolation check</h3></div></div>'});
if ~extrapolation.available
    write_empty_panel(fid,extrapolation.message);
    write_lines(fid,{'</article>'});
    return;
end
write_lines(fid,{'<div class="mini-metrics">'});
write_mini_metric(fid,'Audited rows',int2str(size(extrapolation.audit_data,1)));
write_mini_metric(fid,'Rows outside training range',int2str(numel(extrapolation.outside_rows)));
write_mini_metric(fid,'Outside-row rate',sprintf('%.1f%%',100*numel(extrapolation.outside_rows)/max(1,size(extrapolation.audit_data,1))));
write_mini_metric(fid,'Variables checked',int2str(numel(extrapolation.names)));
write_lines(fid,{'</div>'});
fprintf(fid,'%s\n',input_distribution_svg(extrapolation));
write_lines(fid,{'<div class="table-wrap compact-table"><table><thead><tr><th>Input</th><th>Training min</th><th>Training max</th><th>Audit min</th><th>Audit max</th><th>Outside values</th></tr></thead><tbody>'});
for index = 1:numel(extrapolation.names)
    fprintf(fid,'<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%d</td></tr>\n', ...
        html_escape(extrapolation.names{index}),isymreg_report_format_number(extrapolation.train_min(index)), ...
        isymreg_report_format_number(extrapolation.train_max(index)),isymreg_report_format_number(extrapolation.audit_min(index)), ...
        isymreg_report_format_number(extrapolation.audit_max(index)),extrapolation.outside_count(index));
end
write_lines(fid,{'</tbody></table></div>','<p class="table-note">A row is flagged when at least one input lies outside the axis-aligned range observed in the training partition.</p>','</article>'});

end

function write_constraint_panel(fid,constraints,output_name)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">PHYSICAL CONSTRAINTS</span><h3>Output-bound compliance</h3></div></div>'});
if ~constraints.available
    write_empty_panel(fid,constraints.message);
    write_lines(fid,{'</article>'});
    return;
end
write_lines(fid,{'<div class="mini-metrics">'});
write_mini_metric(fid,'Configured lower bound',isymreg_report_format_number(constraints.lower));
write_mini_metric(fid,'Configured upper bound',isymreg_report_format_number(constraints.upper));
write_mini_metric(fid,'Observed prediction range',[isymreg_report_format_number(constraints.min_prediction) ' to ' isymreg_report_format_number(constraints.max_prediction)]);
write_mini_metric(fid,'Violations',[int2str(constraints.count) ' / ' int2str(constraints.total)]);
write_lines(fid,{'</div>'});
if constraints.count == 0
    status_class = 'check-pass';
    message = ['All evaluated predictions for ' output_name ' satisfy the configured output bounds.'];
else
    status_class = 'check-fail';
    message = [int2str(constraints.count) ' predictions fall outside the configured output bounds for ' output_name '.'];
end
fprintf(fid,'<div class="constraint-result %s"><strong>%s</strong><span>Penalty weight: %s</span></div>\n', ...
    status_class,html_escape(message),isymreg_report_format_number(constraints.penalty_weight));
write_lines(fid,{'<p class="table-note">This check evaluates stored training, validation, and test predictions. It does not prove global compliance outside the observed input domain.</p>','</article>'});

end

function write_pareto_panel(fid,pareto)

write_lines(fid,{'<article class="card wide-on-small">','<div class="card-heading"><div><span class="card-kicker">PARETO COMPLEXITY</span><h3>Accuracy–complexity trade-off</h3></div></div>'});
if ~pareto.available
    write_empty_panel(fid,pareto.message);
    write_lines(fid,{'</article>'});
    return;
end
fprintf(fid,'%s\n',pareto_svg(pareto));
fprintf(fid,'<p class="table-note">%d of %d valid final-population models are non-dominated for maximising training R² while minimising expressional complexity.</p>\n',sum(pareto.front),numel(pareto.front));
write_lines(fid,{'</article>'});

end

function write_empty_panel(fid,message)

fprintf(fid,'<div class="empty-panel"><strong>Not available in this run</strong><p>%s</p></div>\n',html_escape(message));

end

function write_mini_metric(fid,label,value)

fprintf(fid,'<div><span>%s</span><strong>%s</strong></div>\n',html_escape(label),html_escape(value));

end

function write_raw_data_section(fid,raw,exports)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">08</div><h2>Report data and original observations</h2></div>', ...
    '<p>Downloadable analysis data and the complete original-scale dataset with stored partition assignments.</p>','</div>'});
write_export_panel(fid,exports);
write_lines(fid,{ ...
    '<article class="card wide raw-data-card"><div class="card-heading"><div><span class="card-kicker">SOURCE OBSERVATIONS</span><h3>Original-scale data table</h3></div></div>'});
if ~raw.available
    write_empty_panel(fid,raw.message);
    write_lines(fid,{'</article>'});
    return;
end
write_lines(fid,{'<div class="raw-table-scroll"><table class="raw-table"><thead><tr><th>Row</th><th>Partition</th>'});
for column = 1:numel(raw.names)
    fprintf(fid,'<th>%s</th>\n',html_escape(raw.names{column}));
end
write_lines(fid,{'</tr></thead><tbody>'});
for row = 1:size(raw.values,1)
    fprintf(fid,'<tr><td>%d</td><td><span class="partition-label partition-%s">%s</span></td>', ...
        row,lower(raw.partitions{row}),html_escape(raw.partitions{row}));
    for column = 1:size(raw.values,2)
        fprintf(fid,'<td>%s</td>',isymreg_report_format_number(raw.values(row,column)));
    end
    fprintf(fid,'</tr>\n');
end
write_lines(fid,{'</tbody></table></div>', ...
    ['<p class="table-note">Rows: ' int2str(size(raw.values,1)) ' · Variables: ' int2str(size(raw.values,2)) ' · Values are shown before model scaling.</p>'], ...
    '</article>'});

end

function write_export_panel(fid,exports)

write_lines(fid,{'<article class="card wide export-card"><div class="card-heading"><div><span class="card-kicker">REPORT DATA EXPORT</span><h3>Machine-readable results</h3></div></div>'});
if ~exports.available
    write_empty_panel(fid,exports.message);
    write_lines(fid,{'</article>'});
    return;
end
write_lines(fid,{'<div class="export-grid">'});
for item_index = 1:numel(exports.items)
    item = exports.items(item_index);
    fprintf(fid,'<a class="export-link" href="%s" download><span>DOWNLOAD</span><strong>%s</strong><small>%s</small></a>\n', ...
        html_escape(item.href),html_escape(item.label),html_escape(item.href));
end
write_lines(fid,{'</div>', ...
    '<p class="table-note">MAT and JSON contain the combined diagnostic payload. CSV files separate performance, original observations, sensitivity, gene contributions, cross-validation, and model comparison for downstream analysis.</p>', ...
    '</article>'});

end

function write_details(fid,isr,model,report)

write_lines(fid,{'<div class="section-heading">','<div><div class="section-index">09</div><h2>Run details</h2></div>', ...
    '<p>Reproducibility metadata and preprocessing parameters.</p>','</div>', ...
    '<div class="report-grid two-col">','<details class="card" open><summary><span><span class="card-kicker">REPRODUCIBILITY</span><strong>Configuration and run</strong></span><i></i></summary>', ...
    '<div class="detail-table">'});
write_detail(fid,'Configuration',configuration_name(isr));
write_detail(fid,'Fitness function',function_name(isr.fitness.fitfun));
write_detail(fid,'Dataset',report.dataset_name);
write_detail(fid,'Random seed',numeric_field_text(isr.info,'PRNGseed','Not recorded'));
write_detail(fid,'Population size',numeric_field_text(isr.runcontrol,'pop_size','Not recorded'));
write_detail(fid,'Generations elapsed',numeric_field_text(isr.state,'count','Not recorded'));
write_detail(fid,'Independent runs',numeric_field_text(isr.runcontrol,'runs','Not recorded'));
write_detail(fid,'Run time',isymreg_report_field_text(isr.info,'runTime','Not recorded'));
write_detail(fid,'Start time',isymreg_report_field_text(isr.info,'startTime','Not recorded'));
write_detail(fid,'Stop time',isymreg_report_field_text(isr.info,'stopTime','Not recorded'));
write_detail(fid,'Parallel mode',parallel_mode(isr));
write_lines(fid,{'</div></details>','<details class="card" open><summary><span><span class="card-kicker">PREPROCESSING</span><strong>Scale parameters</strong></span><i></i></summary>'});
write_scaler_table(fid,isr,report);
write_lines(fid,{'</details>','<details class="card wide"><summary><span><span class="card-kicker">GENETIC PROGRAMMING</span><strong>Search settings</strong></span><i></i></summary>', ...
    '<div class="detail-table detail-grid">'});
write_detail(fid,'Maximum genes',numeric_field_text(isr.genes,'max_genes','Not recorded'));
write_detail(fid,'Maximum tree depth',numeric_field_text(isr.treedef,'max_depth','Not recorded'));
write_detail(fid,'Maximum nodes',numeric_field_text(isr.treedef,'max_nodes','Not recorded'));
write_detail(fid,'Tournament size',numeric_field_text(isr.selection.tournament,'size','Not recorded'));
write_detail(fid,'Elite fraction',numeric_field_text(isr.selection,'elite_fraction','Not recorded'));
write_detail(fid,'Crossover probability',numeric_field_text(isr.operators.crossover,'p_cross','Not recorded'));
write_detail(fid,'Mutation probability',numeric_field_text(isr.operators.mutation,'p_mutate','Not recorded'));
write_detail(fid,'Function set',join_cell(isr.nodes.functions.active_name_UC,', '));
write_detail(fid,'Selected genes',int2str(model.genes.num_genes));
write_detail(fid,'Selected nodes',int2str(model.numNodes));
write_lines(fid,{'</div></details>','</div>'});

end

function write_detail(fid,label,value)

fprintf(fid,'<div><span>%s</span><strong>%s</strong></div>\n',html_escape(label),html_escape(value));

end

function write_scaler_table(fid,isr,report)

if ~report.scaled
    write_lines(fid,{'<p class="empty-state">No scaler metadata is stored for this run.</p>'});
    return;
end
scaler = isr.userdata.scaler;
names = isr.nodes.inputs.names;
names{scaler.columns} = report.output_name;
write_lines(fid,{'<div class="table-wrap"><table class="scale-table"><thead><tr><th>Variable</th><th>Offset</th><th>Scale</th><th>Forward transform</th></tr></thead><tbody>'});
for index = 1:scaler.columns
    if index > numel(names) || isempty(names{index})
        variable_name = ['x' int2str(index)];
    else
        variable_name = names{index};
    end
    fprintf(fid,'<tr><td>%s</td><td>%s</td><td>%s</td><td>(x − offset) / scale</td></tr>\n', ...
        html_escape(variable_name),isymreg_report_format_number(scaler.offset(index)),isymreg_report_format_number(scaler.scale(index)));
end
write_lines(fid,{'</tbody></table></div>','<p class="table-note">All scaler parameters were fitted on the training partition.</p>'});

end

function value = configuration_name(isr)

if ~isfield(isr.info,'configFile') || isempty(isr.info.configFile)
    value = 'Not recorded';
else
    value = function_name(isr.info.configFile);
end

end

function value = function_name(input)

if isa(input,'function_handle')
    value = func2str(input);
elseif ischar(input)
    value = input;
elseif isstring(input) && isscalar(input)
    value = char(input);
else
    value = 'Not recorded';
end

end

function value = parallel_mode(isr)

if isr.runcontrol.parallel.auto
    value = 'Automatic';
elseif isr.runcontrol.parallel.enable
    value = ['Enabled · ' numeric_field_text(isr.runcontrol.parallel,'numWorkers','unknown') ' workers'];
else
    value = 'Off';
end

end

function value = numeric_field_text(container,field,default_value)

if isfield(container,field) && isnumeric(container.(field)) && isscalar(container.(field))
    value = isymreg_report_format_number(container.(field));
else
    value = default_value;
end

end

function svg = prediction_svg(data,output_name)

actual = data.actual_raw(:);
predicted = data.predicted_raw(:);
count = numel(actual);
width = 680;
height = 300;
left = 58;
right = 18;
top = 28;
bottom = 52;
[minimum,maximum] = plot_limits([actual;predicted]);
x_values = linspace(left,width-right,count);
y_actual = map_values(actual,minimum,maximum,height-bottom,top);
y_predicted = map_values(predicted,minimum,maximum,height-bottom,top);
svg = svg_open(width,height,['Observed and predicted ' output_name]);
svg = [svg chart_grid(width,height,left,right,top,bottom,minimum,maximum)];
svg = [svg sprintf('<polyline class="actual-line" points="%s"/>',point_string(x_values,y_actual))];
svg = [svg sprintf('<polyline class="predicted-line" points="%s"/>',point_string(x_values,y_predicted))];
markers = cell(1,count);
for index = 1:count
    markers{index} = [sprintf('<circle class="actual-point" cx="%.2f" cy="%.2f" r="3"><title>Actual %s</title></circle>', ...
        x_values(index),y_actual(index),isymreg_report_format_number(actual(index))) ...
        sprintf('<circle class="predicted-point" cx="%.2f" cy="%.2f" r="3"><title>Predicted %s</title></circle>', ...
        x_values(index),y_predicted(index),isymreg_report_format_number(predicted(index)))];
end
svg = [svg markers{:}];
svg = [svg sprintf('<text class="axis-label" x="%g" y="%g">Datapoint</text>',width/2,height-10)];
svg = [svg sprintf('<g class="chart-legend"><line class="actual-line" x1="%g" y1="15" x2="%g" y2="15"/><text x="%g" y="19">Actual</text><line class="predicted-line" x1="%g" y1="15" x2="%g" y2="15"/><text x="%g" y="19">Predicted</text></g>',width-220,width-190,width-182,width-110,width-80,width-72)];
svg = [svg '</svg>'];

end

function svg = scatter_svg(datasets,output_name)

actual_parts = cell(1,numel(datasets));
predicted_parts = cell(1,numel(datasets));
for index = 1:numel(datasets)
    if datasets(index).available
        actual_parts{index} = datasets(index).actual_raw(:);
        predicted_parts{index} = datasets(index).predicted_raw(:);
    end
end
actual = vertcat(actual_parts{:});
predicted = vertcat(predicted_parts{:});
width = 680;
height = 360;
left = 64;
right = 24;
top = 32;
bottom = 58;
if isempty(actual)
    svg = empty_svg(width,height,'No prediction data are available.');
    return;
end
[minimum,maximum] = plot_limits([actual;predicted]);
svg = svg_open(width,height,['Predicted versus actual ' output_name]);
svg = [svg chart_grid(width,height,left,right,top,bottom,minimum,maximum)];
identity_x = map_values([minimum maximum],minimum,maximum,left,width-right);
identity_y = map_values([minimum maximum],minimum,maximum,height-bottom,top);
svg = [svg sprintf('<line class="identity-line" x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f"/>',identity_x(1),identity_y(1),identity_x(2),identity_y(2))];
point_parts = cell(1,numel(actual));
point_cursor = 0;
for dataset_index = 1:numel(datasets)
    data = datasets(dataset_index);
    if ~data.available
        continue;
    end
    x_points = map_values(data.actual_raw,minimum,maximum,left,width-right);
    y_points = map_values(data.predicted_raw,minimum,maximum,height-bottom,top);
    for point_index = 1:numel(x_points)
        point_cursor = point_cursor+1;
        point_parts{point_cursor} = sprintf('<circle cx="%.2f" cy="%.2f" r="5" fill="%s" fill-opacity="0.78" stroke="white" stroke-width="1.5"><title>%s · actual %s · predicted %s</title></circle>', ...
            x_points(point_index),y_points(point_index),data.color,html_escape(data.title),isymreg_report_format_number(data.actual_raw(point_index)),isymreg_report_format_number(data.predicted_raw(point_index)));
    end
end
svg = [svg point_parts{:}];
svg = [svg sprintf('<text class="axis-label" x="%g" y="%g">Actual · %s</text>',width/2,height-12,html_escape(output_name))];
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">Predicted</text>',height/2)];
svg = [svg '<g class="chart-legend">'];
legend_x = left + 8;
legend_parts = cell(1,sum([datasets.available]));
legend_cursor = 0;
for index = 1:numel(datasets)
    if datasets(index).available
        legend_cursor = legend_cursor+1;
        legend_parts{legend_cursor} = sprintf('<circle cx="%g" cy="18" r="4" fill="%s"/><text x="%g" y="22">%s</text>',legend_x,datasets(index).color,legend_x+9,html_escape(datasets(index).title));
        legend_x = legend_x + 105;
    end
end
svg = [svg legend_parts{:}];
svg = [svg '</g></svg>'];

end

function svg = residual_svg(datasets)

available = find([datasets.available]);
width = 680;
height = 360;
left = 62;
right = 24;
top = 34;
bottom = 62;
if isempty(available)
    svg = empty_svg(width,height,'No residual data are available.');
    return;
end
maximum = 0;
for index = available
    maximum = max(maximum,max(abs(datasets(index).actual_raw-datasets(index).predicted_raw)));
end
if maximum <= eps
    maximum = 1;
end
group_width = (width-left-right) / numel(available);
bar_width = min(84,group_width*0.42);
svg = svg_open(width,height,'Absolute error by data partition');
tick_parts = cell(1,5);
for tick = 0:4
    value = maximum*tick/4;
    y = map_values(value,0,maximum,height-bottom,top);
    tick_parts{tick+1} = sprintf('<line class="grid-line" x1="%g" y1="%.2f" x2="%g" y2="%.2f"/><text class="tick-label" x="%g" y="%.2f">%s</text>',left,y,width-right,y,left-8,y+4,isymreg_report_format_number(value));
end
svg = [svg tick_parts{:}];
bar_parts = cell(1,numel(available));
for item = 1:numel(available)
    data = datasets(available(item));
    errors = abs(data.actual_raw-data.predicted_raw);
    x_center = left + group_width*(item-0.5);
    median_error = median(errors);
    max_error = max(errors);
    median_y = map_values(median_error,0,maximum,height-bottom,top);
    max_y = map_values(max_error,0,maximum,height-bottom,top);
    bar_parts{item} = [sprintf('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" rx="5" fill="%s" fill-opacity="0.78"><title>Median absolute error %s</title></rect>', ...
        x_center-bar_width/2,median_y,bar_width,height-bottom-median_y,data.color,isymreg_report_format_number(median_error)) ...
        sprintf('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="3"/><circle cx="%.2f" cy="%.2f" r="5" fill="%s"><title>Maximum absolute error %s</title></circle>', ...
        x_center,max_y,x_center,median_y,data.color,x_center,max_y,data.color,isymreg_report_format_number(max_error)) ...
        sprintf('<text class="category-label" x="%.2f" y="%g">%s</text><text class="value-label" x="%.2f" y="%.2f">median %s</text>', ...
        x_center,height-34,html_escape(data.title),x_center,median_y-9,isymreg_report_format_number(median_error))];
end
svg = [svg bar_parts{:}];
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">Absolute error</text>',height/2)];
svg = [svg '</svg>'];

end

function svg = gene_weights_svg(weights)

weights = weights(:);
count = numel(weights);
width = 680;
height = 320;
left = 38;
right = 18;
top = 36;
bottom = 58;
maximum = max(abs(weights));
if maximum <= eps
    maximum = 1;
end
baseline = (top + height-bottom)/2;
slot = (width-left-right)/count;
bar_width = min(58,slot*0.55);
svg = svg_open(width,height,'Bias and gene weights');
svg = [svg sprintf('<line class="grid-line strong" x1="%g" y1="%.2f" x2="%g" y2="%.2f"/>',left,baseline,width-right,baseline)];
bar_parts = cell(1,count);
for index = 1:count
    magnitude = abs(weights(index))/maximum*(height-bottom-top)/2;
    if weights(index) >= 0
        y = baseline-magnitude;
        color = '#2563eb';
    else
        y = baseline;
        color = '#ea580c';
    end
    x = left + slot*(index-0.5)-bar_width/2;
    if index == 1
        label = 'Bias';
    else
        label = ['Gene ' int2str(index-1)];
    end
    label_y = y-8;
    if weights(index) < 0
        label_y = y+magnitude+16;
    end
    bar_parts{index} = [sprintf('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" rx="5" fill="%s"><title>%s %s</title></rect>', ...
        x,y,bar_width,max(magnitude,1),color,html_escape(label),isymreg_report_format_number(weights(index))) ...
        sprintf('<text class="value-label" x="%.2f" y="%.2f">%s</text><text class="category-label" x="%.2f" y="%g">%s</text>', ...
        x+bar_width/2,label_y,isymreg_report_format_number(weights(index)),x+bar_width/2,height-25,html_escape(label))];
end
svg = [svg bar_parts{:}];
svg = [svg '</svg>'];

end

function svg = tree_svg(isr,expression)

tree = isymreg_tree_structure(isr,expression);
count = numel(tree);
depth = ones(1,count);
for index = 2:count
    parent = tree{index}.parentId;
    if ~isempty(parent)
        depth(index) = depth(parent) + 1;
    end
end
max_depth = max(depth);
max_at_level = 1;
for level = 1:max_depth
    max_at_level = max(max_at_level,sum(depth == level));
end
width = max(520,120*(max_at_level+1));
height = max(180,90*max_depth+45);
x = zeros(1,count);
y = zeros(1,count);
for level = 1:max_depth
    members = find(depth == level);
    x(members) = width*(1:numel(members))/(numel(members)+1);
    y(members) = 48 + (level-1)*90;
end
svg = svg_open(width,height,'Gene expression tree');
edge_parts = cell(1,max(0,count-1));
for index = 2:count
    parent = tree{index}.parentId;
    if ~isempty(parent)
        edge_parts{index-1} = sprintf('<path class="tree-edge" d="M %.2f %.2f C %.2f %.2f, %.2f %.2f, %.2f %.2f"/>',x(parent),y(parent)+20,x(parent),y(parent)+48,x(index),y(index)-48,x(index),y(index)-20);
    end
end
svg = [svg edge_parts{:}];
node_parts = cell(1,count);
for index = 1:count
    label = truncate_text(strip_html(tree{index}.name),18);
    node_parts{index} = sprintf('<rect class="tree-node" x="%.2f" y="%.2f" width="104" height="40" rx="10"/><text class="tree-label" x="%.2f" y="%.2f">%s</text>',x(index)-52,y(index)-20,x(index),y(index)+5,html_escape(label));
end
svg = [svg node_parts{:}];
svg = [svg '</svg>'];

end

function svg = residual_scatter_svg(datasets,output_name)

predicted = [];
residual = [];
partition = [];
for index = 1:numel(datasets)
    if datasets(index).available
        predicted = [predicted;datasets(index).predicted_raw(:)];
        residual = [residual;datasets(index).actual_raw(:)-datasets(index).predicted_raw(:)];
        partition = [partition;repmat(index,datasets(index).count,1)];
    end
end
width = 680;
height = 350;
left = 64;
right = 24;
top = 30;
bottom = 58;
if isempty(predicted)
    svg = empty_svg(width,height,'No residual data are available.');
    return;
end
[x_min,x_max] = plot_limits(predicted);
[y_min,y_max] = plot_limits([residual;0]);
svg = svg_open(width,height,'Residuals versus predicted response');
svg = [svg chart_grid(width,height,left,right,top,bottom,y_min,y_max)];
zero_y = map_values(0,y_min,y_max,height-bottom,top);
svg = [svg sprintf('<line class="zero-line" x1="%g" y1="%.2f" x2="%g" y2="%.2f"/>',left,zero_y,width-right,zero_y)];
x_points = map_values(predicted,x_min,x_max,left,width-right);
y_points = map_values(residual,y_min,y_max,height-bottom,top);
for index = 1:numel(x_points)
    color = datasets(partition(index)).color;
    svg = [svg sprintf('<circle cx="%.2f" cy="%.2f" r="4.5" fill="%s" fill-opacity="0.78" stroke="#000" stroke-width="0.7"><title>Predicted %s · residual %s</title></circle>', ...
        x_points(index),y_points(index),color,isymreg_report_format_number(predicted(index)),isymreg_report_format_number(residual(index)))];
end
svg = [svg sprintf('<text class="axis-label" x="%g" y="%g">Predicted · %s</text>',width/2,height-12,html_escape(output_name))];
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">Residual</text>',height/2) '</svg>'];

end

function svg = cross_validation_svg(metrics)

values = metrics.TestRMSE(:);
count = numel(values);
width = 680;
height = 300;
left = 62;
right = 24;
top = 34;
bottom = 60;
[minimum,maximum] = plot_limits(values);
svg = svg_open(width,height,'Cross-validation test RMSE by fold');
svg = [svg chart_grid(width,height,left,right,top,bottom,minimum,maximum)];
x = linspace(left,width-right,count);
y = map_values(values,minimum,maximum,height-bottom,top);
svg = [svg sprintf('<polyline class="cv-line" points="%s"/>',point_string(x,y))];
for index = 1:count
    label = sprintf('R%d F%d',metrics.Repeat(index),metrics.Fold(index));
    svg = [svg sprintf('<circle class="cv-point" cx="%.2f" cy="%.2f" r="5"><title>%s · test RMSE %s</title></circle><text class="category-label" x="%.2f" y="%g">%s</text>', ...
        x(index),y(index),label,isymreg_report_format_number(values(index)),x(index),height-30,label)];
end
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">Test RMSE</text>',height/2) '</svg>'];

end

function svg = uncertainty_svg(uncertainty,output_name)

mean_values = uncertainty.mean(:);
lower = uncertainty.lower(:);
upper = uncertainty.upper(:);
count = numel(mean_values);
width = 680;
height = 330;
left = 62;
right = 24;
top = 30;
bottom = 58;
[minimum,maximum] = plot_limits([lower;upper]);
x = linspace(left,width-right,count);
y_mean = map_values(mean_values,minimum,maximum,height-bottom,top);
y_lower = map_values(lower,minimum,maximum,height-bottom,top);
y_upper = map_values(upper,minimum,maximum,height-bottom,top);
polygon_x = [x fliplr(x)];
polygon_y = [y_upper' fliplr(y_lower')];
svg = svg_open(width,height,'Ensemble uncertainty interval');
svg = [svg chart_grid(width,height,left,right,top,bottom,minimum,maximum)];
svg = [svg sprintf('<polygon class="uncertainty-band" points="%s"/>',point_string(polygon_x,polygon_y))];
svg = [svg sprintf('<polyline class="uncertainty-mean" points="%s"/>',point_string(x,y_mean))];
for index = 1:count
    svg = [svg sprintf('<circle class="uncertainty-point" cx="%.2f" cy="%.2f" r="3"><title>Mean %s · interval %s to %s</title></circle>', ...
        x(index),y_mean(index),isymreg_report_format_number(mean_values(index)),isymreg_report_format_number(lower(index)),isymreg_report_format_number(upper(index)))];
end
svg = [svg sprintf('<text class="axis-label" x="%g" y="%g">Audited input row</text>',width/2,height-12)];
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">%s</text>',height/2,html_escape(output_name)) '</svg>'];

end

function svg = input_distribution_svg(extrapolation)

variable_count = numel(extrapolation.names);
width = 680;
height = max(220,70*variable_count+55);
left = 150;
right = 40;
top = 35;
row_height = (height-top-45)/max(1,variable_count);
svg = svg_open(width,height,'Input training distribution and audited range');
for index = 1:variable_count
    values = [extrapolation.training_data(:,index);extrapolation.audit_data(:,index)];
    [minimum,maximum] = plot_limits(values);
    y = top+(index-0.5)*row_height;
    x_train_min = map_values(extrapolation.train_min(index),minimum,maximum,left,width-right);
    x_train_max = map_values(extrapolation.train_max(index),minimum,maximum,left,width-right);
    x_audit_min = map_values(extrapolation.audit_min(index),minimum,maximum,left,width-right);
    x_audit_max = map_values(extrapolation.audit_max(index),minimum,maximum,left,width-right);
    svg = [svg sprintf('<text class="distribution-label" x="%g" y="%.2f">%s</text>',left-12,y+4,html_escape(extrapolation.names{index}))];
    svg = [svg sprintf('<line class="distribution-axis" x1="%g" y1="%.2f" x2="%g" y2="%.2f"/>',left,y,width-right,y)];
    svg = [svg sprintf('<line class="training-range" x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f"/><circle class="training-end" cx="%.2f" cy="%.2f" r="5"/><circle class="training-end" cx="%.2f" cy="%.2f" r="5"/>', ...
        x_train_min,y,x_train_max,y,x_train_min,y,x_train_max,y)];
    svg = [svg sprintf('<path class="audit-range" d="M %.2f %.2f L %.2f %.2f"/><rect class="audit-end" x="%.2f" y="%.2f" width="8" height="8"/><rect class="audit-end" x="%.2f" y="%.2f" width="8" height="8"/>', ...
        x_audit_min,y-10,x_audit_max,y-10,x_audit_min-4,y-14,x_audit_max-4,y-14)];
    svg = [svg sprintf('<text class="distribution-value" x="%g" y="%.2f">%s</text><text class="distribution-value right" x="%g" y="%.2f">%s</text>', ...
        left,y+20,isymreg_report_format_number(minimum),width-right,y+20,isymreg_report_format_number(maximum))];
end
svg = [svg '<g class="chart-legend"><line class="training-range" x1="430" y1="18" x2="458" y2="18"/><text x="465" y="22">Training range</text><line class="audit-range" x1="555" y1="18" x2="583" y2="18"/><text x="590" y="22">Audit range</text></g></svg>'];

end

function svg = pareto_svg(pareto)

width = 680;
height = 350;
left = 64;
right = 24;
top = 30;
bottom = 58;
[x_min,x_max] = plot_limits(pareto.complexity);
[y_min,y_max] = plot_limits(pareto.r2);
x = map_values(pareto.complexity,x_min,x_max,left,width-right);
y = map_values(pareto.r2,y_min,y_max,height-bottom,top);
svg = svg_open(width,height,'Pareto accuracy and complexity plot');
svg = [svg chart_grid(width,height,left,right,top,bottom,y_min,y_max)];
front_indices = find(pareto.front);
if numel(front_indices) > 1
    [~,order] = sort(pareto.complexity(front_indices));
    ordered = front_indices(order);
    svg = [svg sprintf('<polyline class="pareto-line" points="%s"/>',point_string(x(ordered),y(ordered)))];
end
for index = 1:numel(x)
    model_id = pareto.population_indices(index);
    if pareto.front(index)
        class_name = 'pareto-point front-point';
        radius = 5.5;
    else
        class_name = 'pareto-point';
        radius = 3.8;
    end
    if ~isempty(pareto.selected_index) && model_id == pareto.selected_index
        class_name = 'pareto-point selected-point';
        radius = 7;
    end
    svg = [svg sprintf('<circle class="%s" cx="%.2f" cy="%.2f" r="%.1f"><title>Model %d · complexity %s · training R² %s</title></circle>', ...
        class_name,x(index),y(index),radius,model_id,isymreg_report_format_number(pareto.complexity(index)),isymreg_report_format_number(pareto.r2(index)))];
end
svg = [svg sprintf('<text class="axis-label" x="%g" y="%g">Expressional complexity</text>',width/2,height-12)];
svg = [svg sprintf('<text class="axis-label" transform="translate(16,%g) rotate(-90)">Training R²</text>',height/2)];
svg = [svg '<g class="chart-legend"><circle class="pareto-point" cx="420" cy="17" r="4"/><text x="430" y="21">Population</text><circle class="front-point" cx="505" cy="17" r="5"/><text x="515" y="21">Pareto front</text><circle class="selected-point" cx="594" cy="17" r="6"/><text x="604" y="21">Selected</text></g></svg>'];

end

function svg = sensitivity_svg(sensitivity)

[values,order] = sort(sensitivity.relative_percent,'descend');
labels = sensitivity.names(order);
svg = ranked_bar_svg(labels,values,'Relative standardised input sensitivity','%',1);

end

function svg = gene_contribution_svg(contribution)

[values,order] = sort(contribution.relative_percent,'descend');
labels = contribution.labels(order);
svg = ranked_bar_svg(labels,values,'Relative mean absolute gene contribution','%',1);

end

function svg = comparison_svg(comparison)

values = [comparison.rows.normalised_rmse];
labels = cellfun(@(name,engine) [name ' · ' engine],{comparison.rows.name},{comparison.rows.engine},'UniformOutput',false);
svg = ranked_bar_svg(labels,values,'Training-range-normalised RMSE across surrogate models','',comparison.best_index);

end

function value = format_integer_or_na(number)

if isnumeric(number) && isscalar(number) && isfinite(number)
    value = int2str(round(number));
else
    value = 'N/A';
end

end

function svg = ranked_bar_svg(labels,values,label,unit,highlight_index)

count = numel(values);
width = 760;
height = max(220,58*count+70);
left = 190;
right = 72;
top = 28;
bottom = 44;
maximum = max(values(isfinite(values)));
if isempty(maximum) || maximum <= 0
    maximum = 1;
end
slot = (height-top-bottom)/max(1,count);
bar_height = min(30,slot*0.58);
svg = svg_open(width,height,label);
for tick = 0:4
    tick_value = maximum*tick/4;
    x = map_values(tick_value,0,maximum,left,width-right);
    svg = [svg sprintf('<line class="bar-grid" x1="%.2f" y1="%g" x2="%.2f" y2="%g"/><text class="bar-tick" x="%.2f" y="%g">%s%s</text>', ...
        x,top,x,height-bottom,x,height-18,isymreg_report_format_number(tick_value),html_escape(unit))];
end
for index = 1:count
    y = top+slot*(index-0.5);
    value = values(index);
    if isfinite(value)
        bar_width = max(1,map_values(value,0,maximum,0,width-left-right));
        class_name = 'rank-bar';
        if index == highlight_index
            class_name = 'rank-bar rank-bar-highlight';
        end
        svg = [svg sprintf('<rect class="%s" x="%g" y="%.2f" width="%.2f" height="%.2f" rx="5"><title>%s · %s%s</title></rect>', ...
            class_name,left,y-bar_height/2,bar_width,bar_height,html_escape(labels{index}),isymreg_report_format_number(value),html_escape(unit))];
        svg = [svg sprintf('<text class="bar-value" x="%.2f" y="%.2f">%s%s</text>', ...
            min(width-right+7,left+bar_width+7),y+4,isymreg_report_format_number(value),html_escape(unit))];
    else
        svg = [svg sprintf('<text class="bar-value" x="%g" y="%.2f">N/A</text>',left+7,y+4)];
    end
    svg = [svg sprintf('<text class="bar-label" x="%g" y="%.2f">%s</text>',left-12,y+4,html_escape(truncate_text(labels{index},28)))];
end
svg = [svg '</svg>'];

end

function svg = svg_open(width,height,label)

svg = sprintf('<svg class="report-chart" viewBox="0 0 %d %d" role="img" aria-label="%s">',width,height,html_escape(label));

end

function svg = empty_svg(width,height,message)

svg = [svg_open(width,height,message) sprintf('<text class="empty-svg" x="%g" y="%g">%s</text></svg>',width/2,height/2,html_escape(message))];

end

function svg = chart_grid(width,height,left,right,top,bottom,minimum,maximum)

svg = '';
for tick = 0:4
    value = minimum+(maximum-minimum)*tick/4;
    y = map_values(value,minimum,maximum,height-bottom,top);
    svg = [svg sprintf('<line class="grid-line" x1="%g" y1="%.2f" x2="%g" y2="%.2f"/><text class="tick-label" x="%g" y="%.2f">%s</text>',left,y,width-right,y,left-8,y+4,isymreg_report_format_number(value))];
end

end

function mapped = map_values(values,input_min,input_max,output_min,output_max)

mapped = output_min + (values-input_min)/(input_max-input_min)*(output_max-output_min);

end

function [minimum,maximum] = plot_limits(values)

minimum = min(values);
maximum = max(values);
if maximum-minimum <= max(1,abs(maximum))*eps*10
    padding = max(1,abs(maximum))*0.1;
else
    padding = (maximum-minimum)*0.08;
end
minimum = minimum-padding;
maximum = maximum+padding;

end

function points = point_string(x,y)

points = '';
for index = 1:numel(x)
    points = [points sprintf('%.2f,%.2f ',x(index),y(index))];
end

end

function text_value = strip_html(text_value)

text_value = regexprep(text_value,'<[^>]*>','');

end

function text_value = truncate_text(text_value,max_length)

if numel(text_value) > max_length
    text_value = [text_value(1:max_length-1) '…'];
end

end

function output = format_offset(value)

if value < 0
    output = ['− ' isymreg_report_format_number(abs(value))];
else
    output = ['+ ' isymreg_report_format_number(value)];
end

end

function output = format_signed(value)

if ~isfinite(value)
    output = 'N/A';
elseif value > 0
    output = ['+' isymreg_report_format_number(value)];
else
    output = isymreg_report_format_number(value);
end

end

function output = join_cell(values,separator)

if isempty(values)
    output = 'None';
else
    values = cellfun(@char,values,'UniformOutput',false);
    output = strjoin(values,separator);
end

end

function output = html_escape(input)

if isstring(input)
    input = char(input);
elseif isnumeric(input)
    input = isymreg_report_format_number(input);
end
output = strrep(input,'&','&amp;');
output = strrep(output,'<','&lt;');
output = strrep(output,'>','&gt;');
output = strrep(output,'"','&quot;');
output = strrep(output,'''','&#39;');

end

function write_lines(fid,lines)

for index = 1:numel(lines)
    fprintf(fid,'%s\n',lines{index});
end

end

function write_report_styles(fid)

styles = {
    '<style>'
    ':root{--ink:#000;--muted:#000;--line:#dbe4ef;--paper:#fff;--canvas:#f3f6fa;--blue:#2563eb;--cyan:#0891b2;--violet:#7c3aed;--orange:#ea580c;--green:#059669;--slate:#475569}'
    '*{box-sizing:border-box}'
    'html{scroll-behavior:smooth}'
    'body{margin:0;background:var(--canvas);color:#000;font-family:Arial,Helvetica,sans-serif;font-size:15px;line-height:1.55}'
    '.page-shell{width:min(1480px,calc(100% - 40px));margin:20px auto 56px}'
    '.hero{position:relative;overflow:hidden;color:#000;background:linear-gradient(125deg,#e6edf5 0%,#dce9ef 100%);border-radius:24px;padding:42px 48px 0;box-shadow:0 20px 55px rgba(15,35,64,.2)}'
    '.hero:after{content:"";position:absolute;width:420px;height:420px;border:1px solid rgba(255,255,255,.12);border-radius:50%;right:-150px;top:-240px;box-shadow:0 0 0 72px rgba(255,255,255,.035),0 0 0 144px rgba(255,255,255,.025)}'
    '.hero-top{position:relative;z-index:1;display:flex;align-items:flex-start;justify-content:space-between;gap:24px}'
    '.eyebrow,.card-kicker,.summary-label{font-size:11px;font-weight:800;letter-spacing:.16em;text-transform:uppercase}'
    '.eyebrow{color:#000;margin-bottom:10px}'
    'h1{font-size:clamp(32px,4vw,54px);line-height:1.04;margin:0;letter-spacing:-.035em}'
    '.hero-subtitle{margin:15px 0 4px;color:#000;font-size:17px}'
    '.actions{display:flex;align-items:center;gap:12px;flex-wrap:wrap;justify-content:flex-end}'
    'button{appearance:none;border:1px solid #000;background:#fff;color:#000;border-radius:10px;padding:10px 16px;font:inherit;font-weight:700;cursor:pointer}'
    'button:hover{background:rgba(255,255,255,.2)}'
    '.status{display:inline-flex;align-items:center;gap:8px;width:max-content;border-radius:999px;padding:8px 12px;font-size:12px;font-weight:800;white-space:nowrap}'
    '.status span{width:8px;height:8px;border-radius:50%;background:currentColor;box-shadow:0 0 0 4px rgba(255,255,255,.14)}'
    '.hero .status-good{background:#fff;color:#000;border:1px solid #000}'
    '.hero .status-warn{background:#fff;color:#000;border:1px solid #000}'
    '.summary-panel .status-good{background:#fff;color:#000}.summary-panel .status-warn{background:#fff;color:#000}'
    '.section-nav{position:relative;z-index:1;display:flex;gap:30px;margin-top:36px;border-top:1px solid rgba(255,255,255,.16)}'
    '.section-nav a{color:#000;text-decoration:none;padding:17px 0 15px;font-size:13px;font-weight:700;border-bottom:3px solid transparent}'
    '.section-nav a:hover{color:#000;border-color:#000}'
    '.section{padding:44px 0 4px;scroll-margin-top:20px}'
    '.section-heading{display:flex;align-items:flex-end;justify-content:space-between;gap:30px;margin:0 4px 22px}'
    '.section-heading>div{display:flex;align-items:center;gap:13px}'
    '.section-index{display:grid;place-items:center;width:36px;height:36px;border-radius:10px;background:#dfeaff;color:#000;font-size:12px;font-weight:900}'
    'h2{font-size:27px;letter-spacing:-.025em;margin:0}h3{font-size:18px;letter-spacing:-.015em;margin:3px 0 0}'
    '.section-heading>p{max-width:560px;margin:0;color:var(--muted);text-align:right}'
    '.summary-panel{display:flex;align-items:center;justify-content:space-between;gap:30px;background:#fff;border:1px solid var(--line);border-left:5px solid var(--cyan);border-radius:16px;padding:22px 24px;margin-bottom:16px;box-shadow:0 7px 20px rgba(18,51,84,.055)}'
    '.summary-label{color:var(--cyan)}.summary-panel p{margin:5px 0 0;max-width:980px;font-size:15px}'
    '.kpi-grid{display:grid;grid-template-columns:repeat(6,minmax(0,1fr));gap:13px}'
    '.kpi{position:relative;overflow:hidden;min-height:140px;background:#fff;border:1px solid var(--line);border-radius:16px;padding:20px;box-shadow:0 7px 20px rgba(18,51,84,.045)}'
    '.kpi:before{content:"";position:absolute;top:0;left:0;right:0;height:4px;background:var(--accent)}'
    '.kpi>span{display:block;color:var(--muted);font-size:12px;font-weight:750;text-transform:uppercase;letter-spacing:.04em}.kpi strong{display:block;font-size:29px;line-height:1.2;margin:16px 0 8px;letter-spacing:-.035em}.kpi small{color:var(--muted);font-size:12px}'
    '.accent-blue{--accent:var(--blue)}.accent-cyan{--accent:var(--cyan)}.accent-violet{--accent:var(--violet)}.accent-orange{--accent:var(--orange)}.accent-green{--accent:var(--green)}.accent-slate{--accent:var(--slate)}'
    '.context-strip{display:grid;grid-template-columns:1.2fr 1fr 1fr;background:#e9eff7;border-radius:14px;margin-top:15px;padding:17px 22px;gap:24px}'
    '.context-strip div{display:flex;flex-direction:column}.context-strip span{color:var(--muted);font-size:11px;text-transform:uppercase;letter-spacing:.08em}.context-strip strong{margin-top:3px;font-size:13px}'
    '.report-grid{display:grid;gap:16px}.report-grid.two-col{grid-template-columns:repeat(2,minmax(0,1fr))}'
    '.card{background:var(--paper);border:1px solid var(--line);border-radius:17px;padding:23px;box-shadow:0 7px 20px rgba(18,51,84,.045);min-width:0}.card.wide{grid-column:1/-1}'
    '.card-heading{display:flex;align-items:flex-start;justify-content:space-between;gap:18px;margin-bottom:20px}.card-kicker{color:#000}.pill{display:inline-flex;align-items:center;border-radius:999px;background:#eef3f8;color:#000;padding:6px 10px;font-size:11px;font-weight:750;white-space:nowrap}'
    '.legend-inline{display:flex;gap:16px;color:var(--muted);font-size:12px}.legend-inline span{display:flex;align-items:center;gap:6px}.dot{display:inline-block;width:8px;height:8px;border-radius:50%}.model-dot{background:var(--violet)}.raw-dot{background:var(--cyan)}'
    '.table-wrap{overflow-x:auto}.metric-table,.scale-table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}.metric-table th,.scale-table th{text-align:right;color:#000;background:#f6f8fb;padding:12px 13px;font-size:11px;text-transform:uppercase;letter-spacing:.045em;border-bottom:1px solid var(--line);white-space:nowrap}.metric-table th:first-child,.scale-table th:first-child{text-align:left}.metric-table td,.scale-table td{text-align:right;padding:14px 13px;border-bottom:1px solid #edf1f5;font-size:13px}.metric-table td:first-child,.scale-table td:first-child{text-align:left}.metric-table tbody tr:last-child td,.scale-table tbody tr:last-child td{border-bottom:0}.metric-table small{font-size:9px;color:#000}.raw-value{font-weight:800;color:#000}.partition{display:inline-flex;align-items:center;gap:9px;font-weight:750}.partition i{width:8px;height:8px;border-radius:50%}.unavailable td:last-child{color:#000;font-style:italic;text-align:left}.table-note{color:#000;font-size:12px;margin:14px 0 0}'
    '.formula{overflow:auto;background:linear-gradient(135deg,#f4f8fd,#edf7f9);border:1px solid #d4e5ee;border-radius:13px;padding:24px;color:#000;font-family:Arial,Helvetica,sans-serif;font-size:clamp(17px,2vw,25px);line-height:1.9;text-align:center}.formula.compact{font-size:20px;padding:18px}.formula code,.gene-expression code{font-family:Arial,Helvetica,sans-serif;font-size:.78em}.equation-card{border-top:4px solid var(--cyan)}'
    '.definition-list{list-style:none;padding:0;margin:0}.definition-list li{display:grid;grid-template-columns:72px 1fr;gap:14px;padding:10px 0;border-bottom:1px solid #edf1f5}.definition-list li:last-child{border-bottom:0}.definition-list span{color:var(--muted)}'
    '.property-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1px;background:var(--line);border:1px solid var(--line);border-radius:12px;overflow:hidden}.property-grid div{background:#fff;padding:14px}.property-grid span{display:block;color:var(--muted);font-size:11px;text-transform:uppercase;letter-spacing:.05em}.property-grid strong{display:block;margin-top:4px;font-size:14px}'
    '.gene-grid,.prediction-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin-top:16px}.gene-expression{overflow:auto;border-left:3px solid var(--violet);background:#f8f6ff;color:#000;padding:13px 15px;margin-bottom:16px;font-family:Arial,Helvetica,sans-serif}.gene-card{break-inside:avoid}'
    '.report-chart{display:block;width:100%;height:auto;overflow:visible}.grid-line{stroke:#e2e8f0;stroke-width:1}.grid-line.strong{stroke:#aebdcd;stroke-width:1.5}.tick-label{fill:#7a8798;font-size:10px;text-anchor:end}.axis-label{fill:#617087;font-size:11px;text-anchor:middle;font-weight:700}.category-label{fill:#617087;font-size:11px;text-anchor:middle;font-weight:700}.value-label{fill:#30445b;font-size:10px;text-anchor:middle;font-weight:800}.chart-legend text{fill:#617087;font-size:10px}.actual-line{fill:none;stroke:#10233f;stroke-width:2.2}.predicted-line{fill:none;stroke:#0891b2;stroke-width:2.2;stroke-dasharray:6 4}.actual-point{fill:#10233f}.predicted-point{fill:#0891b2}.identity-line{stroke:#94a3b8;stroke-width:2;stroke-dasharray:6 5}.tree-edge{fill:none;stroke:#9fb4c9;stroke-width:2}.tree-node{fill:#fff;stroke:#2563eb;stroke-width:1.5}.tree-label{fill:#1b3656;font-size:11px;font-weight:700;text-anchor:middle}.empty-svg{fill:#8090a3;font-size:13px;text-anchor:middle}'
    '.mini-metrics{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:9px;margin:0 0 16px}.mini-metrics>div{background:#f5f7fa;border:1px solid var(--line);border-radius:10px;padding:11px}.mini-metrics span{display:block;font-size:10px;text-transform:uppercase;letter-spacing:.05em}.mini-metrics strong{display:block;margin-top:4px;font-size:14px;font-variant-numeric:tabular-nums}.compact-table table,.raw-table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}.compact-table th,.compact-table td,.raw-table th,.raw-table td{padding:9px 11px;border-bottom:1px solid #d8d8d8;text-align:right;white-space:nowrap;font-size:12px}.compact-table th:first-child,.compact-table td:first-child,.raw-table th:first-child,.raw-table td:first-child,.raw-table th:nth-child(2),.raw-table td:nth-child(2){text-align:left}.compact-table th,.raw-table th{position:sticky;top:0;z-index:1;background:#f1f1f1;font-size:10px;text-transform:uppercase;letter-spacing:.045em}.empty-panel{border:1px dashed #888;background:#fafafa;border-radius:12px;padding:24px}.empty-panel p{margin:6px 0 0}.constraint-result{display:flex;align-items:center;justify-content:space-between;gap:16px;border:2px solid #000;border-radius:12px;padding:18px}.constraint-result span{font-size:12px}.check-pass{background:#edf8f1}.check-fail{background:#fff0eb}.raw-table-scroll{max-height:620px;overflow:auto;border:1px solid #b8b8b8;border-radius:10px}.partition-label{display:inline-block;border:1px solid #000;border-radius:999px;padding:2px 8px;font-size:10px}.zero-line{stroke:#000;stroke-width:1.5;stroke-dasharray:5 4}.cv-line,.uncertainty-mean,.pareto-line{fill:none;stroke:#000;stroke-width:2}.cv-point,.uncertainty-point{fill:#fff;stroke:#000;stroke-width:2}.uncertainty-band{fill:#b9dbea;fill-opacity:.75;stroke:none}.pareto-point{fill:#aaa;stroke:#000;stroke-width:1}.front-point{fill:#fff;stroke:#000;stroke-width:2}.selected-point{fill:#000;stroke:#000;stroke-width:2}.distribution-label{font-size:11px;font-weight:700;text-anchor:end}.distribution-value{font-size:9px;text-anchor:start}.distribution-value.right{text-anchor:end}.distribution-axis{stroke:#ccc;stroke-width:1}.training-range{stroke:#000;stroke-width:6;stroke-linecap:round}.training-end{fill:#fff;stroke:#000;stroke-width:2}.audit-range{stroke:#555;stroke-width:2;stroke-dasharray:4 3}.audit-end{fill:#fff;stroke:#000;stroke-width:1.5}'
    '.automatic-findings{margin-top:16px}.finding-list{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px}.finding{display:grid;grid-template-columns:78px 1fr;gap:13px;align-items:start;border:1px solid #bbb;border-left:4px solid #000;border-radius:11px;padding:13px;background:#fafafa}.finding>span{font-size:9px;font-weight:900;letter-spacing:.08em}.finding p{margin:0}.export-card{margin-bottom:16px}.export-grid{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:10px}.export-link{display:flex;min-height:112px;flex-direction:column;border:1px solid #aaa;border-radius:12px;padding:14px;text-decoration:none;background:#f8f8f8;overflow-wrap:anywhere}.export-link:hover{background:#eee}.export-link span{font-size:9px;font-weight:900;letter-spacing:.1em}.export-link strong{margin-top:9px;font-size:13px}.export-link small{margin-top:auto;padding-top:8px;font-size:10px}.comparison-table .best-row{background:#e9eef5;font-weight:800}.compact-table .expression-cell{text-align:left;max-width:280px;overflow-wrap:anywhere;white-space:normal}.bar-grid{stroke:#ddd;stroke-width:1}.bar-tick{font-size:9px;text-anchor:middle}.bar-label{font-size:11px;font-weight:700;text-anchor:end}.bar-value{font-size:10px;font-weight:800;text-anchor:start}.rank-bar{fill:#aaa;stroke:#000;stroke-width:1}.rank-bar-highlight{fill:#000}'
    'details.card{padding:0}details summary{display:flex;align-items:center;justify-content:space-between;gap:16px;cursor:pointer;list-style:none;padding:22px}details summary::-webkit-details-marker{display:none}details summary i{width:10px;height:10px;border-right:2px solid #64809b;border-bottom:2px solid #64809b;transform:rotate(45deg);transition:.2s}details[open] summary i{transform:rotate(225deg)}details summary span span{display:block}details summary strong{display:block;font-size:17px;margin-top:3px}.detail-table{padding:0 22px 22px}.detail-table>div{display:grid;grid-template-columns:minmax(145px,.7fr) 1.3fr;gap:18px;padding:10px 0;border-bottom:1px solid #edf1f5}.detail-table>div:last-child{border-bottom:0}.detail-table span{color:var(--muted);font-size:12px}.detail-table strong{font-size:12px;text-align:right;overflow-wrap:anywhere}.detail-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:0 38px}.empty-state{padding:0 22px 22px;color:var(--muted)}'
    'footer{margin:38px 4px 0;padding-top:18px;border-top:1px solid #ccd7e4;color:#000;font-size:11px;text-align:center}'
    'body,body *{font-family:Arial,Helvetica,sans-serif!important;color:#000!important}.hero{background:linear-gradient(125deg,#e6edf5 0%,#dce9ef 100%)}.hero:after{border-color:rgba(0,0,0,.12);box-shadow:0 0 0 72px rgba(0,0,0,.025),0 0 0 144px rgba(0,0,0,.018)}button{background:#fff;border-color:#000}.hero .status-good,.hero .status-warn,.summary-panel .status-good,.summary-panel .status-warn{color:#000;background:#fff;border:1px solid #000}.section-nav{border-color:rgba(0,0,0,.2)}.section-nav a,.section-nav a:hover{color:#000}.formula,.formula code,.gene-expression,.gene-expression code{font-family:Arial,Helvetica,sans-serif!important;color:#000!important}svg text{fill:#000!important;font-family:Arial,Helvetica,sans-serif!important}'
    '@media(max-width:1120px){.kpi-grid{grid-template-columns:repeat(3,minmax(0,1fr))}}'
    '@media(max-width:760px){.page-shell{width:min(100% - 20px,1480px);margin-top:10px}.hero{padding:30px 24px 0;border-radius:18px}.hero-top,.section-heading,.summary-panel{align-items:flex-start;flex-direction:column}.hero-top>div:first-child,.summary-panel>div,.section-heading>p{width:100%;min-width:0}.section-heading>p{text-align:left}.hero-subtitle{overflow-wrap:anywhere}.actions{justify-content:flex-start}.section-nav{overflow-x:auto;gap:22px}.kpi-grid,.report-grid.two-col,.gene-grid,.prediction-grid,.context-strip,.mini-metrics,.finding-list,.export-grid{grid-template-columns:1fr}.context-strip{gap:12px}.card{padding:18px}.detail-grid{grid-template-columns:1fr}.detail-table>div{grid-template-columns:1fr;gap:4px}.detail-table strong{text-align:left}.wide-on-small{grid-column:1/-1}}'
    '@media print{@page{size:A4 landscape;margin:10mm}body{background:#fff;color:#000;font-size:10pt}.page-shell{width:100%;margin:0}.screen-only{display:none!important}.hero{background:#e6edf5!important;-webkit-print-color-adjust:exact;print-color-adjust:exact;border-radius:0;padding:20px 24px}.hero:after{display:none}h1{font-size:27pt}.section{padding-top:24px}.section-heading{flex-direction:row;align-items:flex-end;margin-bottom:12px}.section-heading>p{width:auto;text-align:right}.summary-panel{flex-direction:row;align-items:center}.summary-panel,.card,.kpi,.context-strip{box-shadow:none;break-inside:avoid}.kpi-grid{grid-template-columns:repeat(6,1fr)}.kpi{min-height:95px;padding:13px}.kpi strong{font-size:18pt;margin:8px 0 4px}.context-strip{grid-template-columns:1.2fr 1fr 1fr}.context-strip,.formula,.metric-table th,.scale-table th{-webkit-print-color-adjust:exact;print-color-adjust:exact}.gene-grid,.prediction-grid,.report-grid.two-col{grid-template-columns:repeat(2,1fr)}details:not([open])>:not(summary){display:block!important}details summary{cursor:default}.report-chart{max-height:255px}.raw-table-scroll{max-height:none;overflow:visible}.raw-table th{position:static}.section{break-before:auto}.equation-card{break-after:avoid}footer{margin-top:20px}}'
    '</style>'};
write_lines(fid,styles);

end
