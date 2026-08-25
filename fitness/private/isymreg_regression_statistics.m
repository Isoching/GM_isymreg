function statistics = isymreg_regression_statistics(isr,response,gene_outputs)

statistics.available = false;
statistics.p_values = [];
statistics.toolbox = [];
if ~isr.userdata.stats || ~isr.info.toolbox.stats()
    return;
end

warning_state = warning;
restore_warning = onCleanup(@() warning(warning_state));
warning off
toolbox_statistics = regstats(response,gene_outputs);
statistics.available = true;
statistics.p_values = toolbox_statistics.tstat.pval;
statistics.toolbox = toolbox_statistics;
clear restore_warning

end
