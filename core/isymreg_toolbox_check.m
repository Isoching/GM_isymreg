function [symbolic_result,parallel_result,statistics_result] = isymreg_toolbox_check

symbolic_result = @() (ismember('Symbolic Math Toolbox',installed_toolboxes()) && license('test','symbolic_toolbox'));
parallel_result = @() (ismember('Parallel Computing Toolbox',installed_toolboxes()) && license('test','distrib_computing_toolbox'));
statistics_result = @() ((ismember('Statistics Toolbox',installed_toolboxes()) || ...
    ismember('Statistics and Machine Learning Toolbox',installed_toolboxes())) && license('test','statistics_toolbox'));

function toolboxes = installed_toolboxes

versions = ver;
toolboxes = {versions.Name};
