function [validation_fitness,isr,prediction_validation] = isymreg_validate_regression_model(isr)

partitions = isymreg_dataset_partitions(isr,'validation');
validation = partitions(2);
if ~validation.available
    error('ISYMREG:MissingValidationData','Cannot perform holdout validation because %s',lower(validation.message));
end

model = isymreg_resolve_model(isr,'best');
try
    design_matrix = isymreg_evaluate_genes(isr,model.evaluation_strings,validation.inputs, ...
        struct('partition','validation','expression_format','decoded'));
    prediction_validation = design_matrix*model.coefficients;
    output_options = isymreg_regression_output_options( ...
        isr,validation.output_count);
    validation_metrics = isymreg_regression_metrics( ...
        validation.response,prediction_validation,output_options);
    validation_fitness = validation_metrics.rmse;
catch
    validation_fitness = Inf;
    prediction_validation = [];
    return;
end

isr = isymreg_update_validation_state(isr,validation_fitness);

end
