function [fitness,isr,coefficients,prediction_train,fitness_test,prediction_test,p_values,r2_train,r2_test,r2_validation,design_train,design_test,design_validation,prediction_validation] = isymreg_regression_fitness(evaluation_strings,isr)

[coefficients,prediction_train,fitness_test,prediction_test,p_values, ...
    r2_train,r2_test,r2_validation,design_train,design_test, ...
    design_validation,prediction_validation] = empty_outputs;
fitness = Inf;

reuse_coefficients = isr.state.run_completed && ...
    (~isfield(isr.state,'force_compute_theta') || ~isr.state.force_compute_theta);
if reuse_coefficients
    coefficients = isr.fitness.returnvalues{isr.state.current_individual};
end

try
    fit_result = isymreg_compute_regression_fit( ...
        evaluation_strings,isr,coefficients,isr.state.run_completed);
catch
    isr.fitness.returnvalues{isr.state.current_individual} = [];
    return;
end

fitness = fit_result.fitness;
coefficients = fit_result.coefficients;
isr.fitness.returnvalues{isr.state.current_individual} = coefficients;

training = fit_result.partitions(1);
prediction_train = training.prediction;
design_train = training.design_matrix;
r2_train = training.metrics.r2;

validation = fit_result.partitions(2);
if validation.available
    prediction_validation = validation.prediction;
    design_validation = validation.design_matrix;
    r2_validation = validation.metrics.r2;
end

testing = fit_result.partitions(3);
if testing.available
    fitness_test = testing.metrics.rmse;
    prediction_test = testing.prediction;
    design_test = testing.design_matrix;
    r2_test = testing.metrics.r2;
end

statistics = struct('available',false,'p_values',[],'toolbox',[]);
if isr.state.run_completed && fit_result.output_count == 1
    statistics = isymreg_regression_statistics( ...
        isr,training.response,training.gene_outputs);
    p_values = statistics.p_values;
elseif isr.state.run_completed
    statistics.reason = 'Classical single-response coefficient statistics are unavailable for multi-output models.';
end

if isr.state.run_completed && isr.userdata.showgraphs && ...
        fit_result.output_count == 1 && exist('isymreg_plot_regression_fit','file') == 2
    isymreg_plot_regression_fit(isr,fit_result,statistics);
end

end

function [coefficients,prediction_train,fitness_test,prediction_test,p_values, ...
        r2_train,r2_test,r2_validation,design_train,design_test, ...
        design_validation,prediction_validation] = empty_outputs

coefficients = [];
prediction_train = [];
fitness_test = [];
prediction_test = [];
p_values = [];
r2_train = [];
r2_test = [];
r2_validation = [];
design_train = [];
design_test = [];
design_validation = [];
prediction_validation = [];

end
