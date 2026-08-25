function figure_handle = isymreg_plot_input_frequency(frequencies,title_text,window_name,use_tight_axis)

figure_handle = figure;
set(figure_handle,'name',window_name,'numbertitle','off');
axes_handle = gca;
bar(axes_handle,frequencies);

if ~verLessThan('matlab','8.4')
    axes_handle.Children.FaceColor = [0 0.45 0.74];
    axes_handle.Children.BaseLine.Visible = 'off';
else
    bars = get(axes_handle,'Children');
    set(bars,'FaceColor',[0 0.45 0.74],'ShowBaseLine','off');
end

if use_tight_axis
    axis tight;
end

grid on;
xlabel('Input');
ylabel('Input frequency');
title(title_text,'FontWeight','bold');
