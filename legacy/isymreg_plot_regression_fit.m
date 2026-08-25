function isymreg_plot_regression_fit(isr,fit_result,statistics)

available = [fit_result.partitions.available];
dataset_name = '';
if ~isempty(isr.userdata.name)
    dataset_name = ['Data: ' isr.userdata.name];
end

figure('name','ISYMREG Multigene regression. Model predictions.','numbertitle','off');
plot_position = 0;
for partition_index = find(available)
    plot_position = plot_position+1;
    subplot(sum(available),1,plot_position);
    item = fit_result.partitions(partition_index);
    plot(item.prediction,'Color',[0.85 0.33 0.1]);
    hold on
    plot(item.response,'Color',[0 0.45 0.74]);
    axis tight
    ylabel('y');
    xlabel('Data point');
    if plot_position == 1
        legend('Predicted','Actual');
        title({dataset_name,metric_title(item)},'interpreter','tex');
    else
        title(metric_title(item),'interpreter','tex');
    end
    hold off
end

figure('name','ISYMREG Multigene regression. Model prediction scatterplot.','numbertitle','off');
plot_position = 0;
for partition_index = find(available)
    plot_position = plot_position+1;
    subplot(sum(available),1,plot_position);
    item = fit_result.partitions(partition_index);
    actual = item.response;
    limits = plot_limits([actual;item.prediction]);
    axis([limits limits]);
    identity_line = line(limits,limits);
    set(identity_line,'color','black','LineWidth',1);
    hold on
    scatter(actual,item.prediction,'o','MarkerFaceColor',[0 0.45 0.74],'MarkerEdgeColor','none');
    box on
    grid on
    hold off
    ylabel('Predicted');
    xlabel('Actual');
    if plot_position == 1
        title({dataset_name,metric_title(item)},'interpreter','tex');
    else
        title(metric_title(item),'interpreter','tex');
    end
end

if statistics.available
    plot_gene_statistics(fit_result,statistics,dataset_name);
end

end

function output = metric_title(partition)

output = ['RMS ' lower(partition.title) ' set error: ' ...
    num2str(partition.metrics.rmse) '  R^2: ' num2str(partition.metrics.r2)];

end

function limits = plot_limits(values)

minimum = min(values);
maximum = max(values);
if minimum == maximum
    padding = max(1,abs(minimum)*0.05);
    minimum = minimum-padding;
    maximum = maximum+padding;
end
limits = [minimum maximum];

end

function plot_gene_statistics(fit_result,statistics,dataset_name)

gene_count = numel(fit_result.coefficients)-1;
gene_labels = cell(1,gene_count+1);
gene_labels{1} = 'Bias';
for gene_index = 1:gene_count
    gene_labels{gene_index+1} = ['Gene ' int2str(gene_index)];
end

statistics_figure = figure;
coefficients_axes = subplot(2,1,1);
set(statistics_figure,'name','ISYMREG P-values of model genes (on training data)','numbertitle','off');
gene_bar = bar(coefficients_axes,statistics.toolbox.beta);
set(coefficients_axes,'xtick',1:(gene_count+1));
set(coefficients_axes,'xticklabel',gene_labels);
title(coefficients_axes,{dataset_name,'Gene weights'});

p_value_axes = subplot(2,1,2);
p_value_bar = bar(p_value_axes,statistics.p_values);
if ~verLessThan('matlab','8.4')
    p_value_bar.FaceColor = [0 0.45 0.74];
    p_value_bar.BaseLine.Visible = 'off';
    gene_bar.FaceColor = [0 0.45 0.74];
else
    p_value_bars = get(p_value_axes,'Children');
    set(p_value_bars,'FaceColor',[0 0.45 0.74],'ShowBaseLine','off');
    coefficient_bars = get(coefficients_axes,'Children');
    set(coefficient_bars,'FaceColor',[0 0.45 0.74]);
end
set(p_value_axes,'xtick',1:(gene_count+1));
set(p_value_axes,'xticklabel',gene_labels);
title(p_value_axes,'P value');
xlabel(p_value_axes,['R^2 = ' num2str(fit_result.partitions(1).metrics.r2)]);

end
