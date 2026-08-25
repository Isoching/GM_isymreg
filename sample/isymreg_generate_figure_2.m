function files = isymreg_generate_figure_2(output_folder)

if nargin < 1 || isempty(output_folder)
    output_folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Results','sample_benchmark');
end
if exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end
sample = isymreg_load_project_sample();
development = sample.indices.development;
test = sample.indices.test;

figure_handle = figure('Visible','off','Color','w','Units','pixels','Position',[80 80 1800 1120]);
layout = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

axis_handle = nexttile(layout,1);
hold(axis_handle,'on');
colors = lines(8);
for variable_index = 1:8
    histogram(axis_handle,sample.feature_values(:,variable_index),20, ...
        'Normalization','probability','DisplayStyle','stairs','LineWidth',1.35, ...
        'EdgeColor',colors(variable_index,:));
end
hold(axis_handle,'off');
xlabel(axis_handle,'Reduced decision-variable value');
ylabel(axis_handle,'Probability');
title(axis_handle,'(a) Sobol marginals for 8 decisions');
legend(axis_handle,short_decision_names(sample.decision_names),'Location','bestoutside','FontSize',7);

axis_handle = nexttile(layout,2);
scatter(axis_handle,sample.decision_values(development,1),sample.decision_values(development,3),8, ...
    sample.decision_values(development,6),'filled','MarkerFaceAlpha',0.32);
xlabel(axis_handle,'Pressure (bar)');
ylabel(axis_handle,'Current density (A cm^{-2})');
title(axis_handle,'(b) Two-dimensional coverage');
colorbar(axis_handle);
text(axis_handle,0.02,0.96,'Colour: conversion','Units','normalized', ...
    'VerticalAlignment','top','FontSize',8);

axis_handle = nexttile(layout,3);
hold(axis_handle,'on');
response_colors = [0.05 0.25 0.65;0.75 0.18 0.12;0.10 0.55 0.32];
standardised_responses = standardise_columns(sample.response_values);
for response_index = 1:3
    histogram(axis_handle,standardised_responses(:,response_index),24, ...
        'Normalization','probability','DisplayStyle','stairs','LineWidth',1.8, ...
        'EdgeColor',response_colors(response_index,:));
end
hold(axis_handle,'off');
xlabel(axis_handle,'Standardised response');
ylabel(axis_handle,'Probability');
title(axis_handle,'(c) CU, SEC and CAPEX proxy');
legend(axis_handle,sample.response_names,'Location','best','FontSize',8);

axis_handle = nexttile(layout,4);
[principal_scores,maximum_shift] = partition_projection(sample.feature_values,development,test);
hold(axis_handle,'on');
histogram(axis_handle,principal_scores(development),25,'Normalization','probability', ...
    'DisplayStyle','stairs','LineWidth',1.8,'EdgeColor',[0.05 0.25 0.65]);
histogram(axis_handle,principal_scores(test),25,'Normalization','probability', ...
    'DisplayStyle','stairs','LineWidth',1.8,'EdgeColor',[0.75 0.18 0.12]);
hold(axis_handle,'off');
xlabel(axis_handle,'First principal-component score');
ylabel(axis_handle,'Probability');
title(axis_handle,'(d) Development versus untouched test');
legend(axis_handle,{'Development, n = 2400','Untouched test, n = 600'},'Location','best','FontSize',8);
text(axis_handle,0.02,0.96,sprintf('Max standardised mean shift = %.3f',maximum_shift), ...
    'Units','normalized','VerticalAlignment','top','FontSize',8);

axis_handle = nexttile(layout,5);
imagesc(axis_handle,sample.audit.spearman,[-1 1]);
axis(axis_handle,'square');
colormap(axis_handle,blue_red_map(256));
colorbar(axis_handle);
xticks(axis_handle,1:15);
yticks(axis_handle,1:15);
xticklabels(axis_handle,feature_labels());
yticklabels(axis_handle,feature_labels());
xtickangle(axis_handle,55);
title(axis_handle,'(e) 15-feature Spearman matrix');

axis_handle = nexttile(layout,6);
semilogy(axis_handle,1:numel(sample.audit.singular_values),sample.audit.singular_values, ...
    '-o','Color',[0.05 0.25 0.65],'MarkerFaceColor','w','LineWidth',1.8,'MarkerSize',5);
xlim(axis_handle,[1 15]);
xticks(axis_handle,1:15);
xlabel(axis_handle,'Singular-value index');
ylabel(axis_handle,'Singular value');
title(axis_handle,'(f) Linear-rank audit');
text(axis_handle,0.04,0.08,sprintf('Rank = %d/15\nCondition number = %.2f', ...
    sample.audit.effective_rank,sample.audit.condition_number),'Units','normalized', ...
    'FontSize',9,'VerticalAlignment','bottom');

all_axes = findall(figure_handle,'Type','axes');
set(all_axes,'FontName','Arial','XColor','k','YColor','k','Color','w', ...
    'LineWidth',0.8,'Box','on');
set(findall(figure_handle,'Type','text'),'FontName','Arial','Color','k');
sgtitle(layout,['Fig. 2. Sampling characteristics, data distributions and audit of the ' ...
    'reduced physics-informed feature space'],'FontName','Arial','FontWeight','bold','Color','k');

base = fullfile(output_folder,'Fig_2_sampling_feature_audit');
files.png = [base '.png'];
files.pdf = [base '.pdf'];
files.fig = [base '.fig'];
files.spearman = [base '_spearman_supplement.csv'];
files.singular_values = [base '_singular_values.csv'];
files.summary = [base '_summary.csv'];
exportgraphics(figure_handle,files.png,'Resolution',300);
exportgraphics(figure_handle,files.pdf,'ContentType','vector');
savefig(figure_handle,files.fig);
close(figure_handle);

spearman_table = array2table(sample.audit.spearman,'VariableNames',sample.feature_names, ...
    'RowNames',sample.feature_names);
writetable(spearman_table,files.spearman,'WriteRowNames',true);
singular_table = table((1:15)',sample.audit.singular_values, ...
    'VariableNames',{'Index','SingularValue'});
writetable(singular_table,files.singular_values);
summary_table = table(size(sample.feature_values,1),numel(development),numel(test), ...
    size(sample.decision_values,2),size(sample.feature_values,2)-size(sample.decision_values,2), ...
    sample.audit.feature_count,sample.audit.effective_rank,sample.audit.condition_number,maximum_shift, ...
    'VariableNames',{'TotalSamples','DevelopmentSamples','UntouchedTestSamples', ...
    'DecisionVariables','EngineeredFeatures','TotalFeatures','EffectiveRank','ConditionNumber', ...
    'MaximumStandardisedMeanShift'});
writetable(summary_table,files.summary);

end

function labels = short_decision_names(names)

labels = cellfun(@(value) strrep(value,'_',' '),names,'UniformOutput',false);

end

function labels = feature_labels()

labels = arrayfun(@(index) ['F' int2str(index)],1:15,'UniformOutput',false);

end

function values = standardise_columns(values)

values = (values-mean(values,1))./std(values,0,1);

end

function [scores,maximum_shift] = partition_projection(features,development,test)

development_mean = mean(features(development,:),1);
development_scale = std(features(development,:),0,1);
development_scale(development_scale <= eps) = 1;
standardised = (features-development_mean)./development_scale;
[~,~,coefficients] = svd(standardised(development,:),'econ');
scores = standardised*coefficients(:,1);
maximum_shift = max(abs(mean(standardised(test,:),1)));

end

function colors = blue_red_map(count)

half = ceil(count/2);
blue = [linspace(0.1,1,half)' linspace(0.25,1,half)' ones(half,1)];
red_count = count-half;
red = [ones(red_count,1) linspace(1,0.2,red_count)' linspace(1,0.1,red_count)'];
colors = [blue;red];

end
