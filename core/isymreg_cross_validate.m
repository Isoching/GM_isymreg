function report = isymreg_cross_validate(config_function,options)

if nargin < 2 || isempty(options)
    options = struct;
end

options = complete_options(options);
base_configuration = feval(config_function,isymreg_defaults());
if ~isfield(base_configuration.userdata,'raw_data')
    error('ISYMREG:MissingRawData','Cross-validation requires isr.userdata.raw_data in the configuration.');
end

raw_data = base_configuration.userdata.raw_data;
sample_count = size(raw_data,1);
if options.folds > sample_count
    error('ISYMREG:TooManyFolds','The number of folds cannot exceed the number of samples.');
end

metric_count = options.folds * options.repeats;
repeat_column = zeros(metric_count,1);
fold_column = zeros(metric_count,1);
seed_column = zeros(metric_count,1);
train_rmse = zeros(metric_count,1);
validation_rmse = zeros(metric_count,1);
test_rmse = zeros(metric_count,1);
test_r2 = zeros(metric_count,1);
models = cell(metric_count,1);
row = 0;

base_partitions = isymreg_dataset_partitions(base_configuration,'train');
if ~base_partitions(1).available
    error('ISYMREG:MissingTrainingData','%s',base_partitions(1).message);
end
if base_partitions(1).output_count ~= 1
    error('ISYMREG:MultiOutputCrossValidationUnsupported', ...
        'Repeated cross-validation currently supports a single response column.');
end
original_scaler = base_configuration.userdata.scaler;
response_column = original_scaler.columns;
physical_bounds = base_configuration.fitness.constraints.output_bounds .* ...
    original_scaler.scale(response_column) + original_scaler.offset(response_column);

for repeat_index = 1:options.repeats
    assignments = fold_assignments(sample_count,options.folds,options.seed + repeat_index - 1);
    for fold_index = 1:options.folds
        row = row + 1;
        test_indices = assignments == fold_index;
        development_data = raw_data(~test_indices,:);
        test_data_raw = raw_data(test_indices,:);
        inner_split = isymreg_split_data(development_data, ...
            [1 - options.validation_fraction options.validation_fraction 0], ...
            options.seed + row * 17);
        fold_scaler = isymreg_fit_scaler(inner_split.train);
        fold_data.train = isymreg_apply_scaler(inner_split.train,fold_scaler);
        fold_data.validation = isymreg_apply_scaler(inner_split.validation,fold_scaler);
        fold_data.test = isymreg_apply_scaler(test_data_raw,fold_scaler);
        fold_data.raw_train = inner_split.train;
        fold_data.raw_validation = inner_split.validation;
        fold_data.raw_test = test_data_raw;
        fold_data.scaler = fold_scaler;
        current_seed = options.seed + row - 1;
        run_config = @(isr) fold_config(isr,config_function,fold_data,options, ...
            physical_bounds,response_column);
        isr = isymreg_run(run_config,current_seed);
        selector = 'best';
        if isfield(isr.results,'selected')
            selector = 'selected';
        elseif isfield(isr.results,'valbest')
            selector = 'valbest';
        end

        training_prediction = isymreg_predict(isr,inner_split.train(:,1:end-1),selector,true);
        validation_prediction = isymreg_predict(isr,inner_split.validation(:,1:end-1),selector,true);
        test_audit = isymreg_get_test_audit(isr,selector);
        test_prediction = isymreg_inverse_scaler( ...
            test_audit.prediction,fold_scaler,response_column);
        test_response = isymreg_inverse_scaler( ...
            test_audit.response,fold_scaler,response_column);
        training_metrics = isymreg_regression_metrics(inner_split.train(:,end),training_prediction);
        validation_metrics = isymreg_regression_metrics(inner_split.validation(:,end),validation_prediction);
        testing_metrics = isymreg_regression_metrics(test_response,test_prediction);

        repeat_column(row) = repeat_index;
        fold_column(row) = fold_index;
        seed_column(row) = current_seed;
        train_rmse(row) = training_metrics.rmse;
        validation_rmse(row) = validation_metrics.rmse;
        test_rmse(row) = testing_metrics.rmse;
        test_r2(row) = testing_metrics.r2;
        models{row} = isr;
    end
end

report.metrics = table(repeat_column,fold_column,seed_column,train_rmse, ...
    validation_rmse,test_rmse,test_r2,'VariableNames', ...
    {'Repeat','Fold','Seed','TrainRMSE','ValidationRMSE','TestRMSE','TestR2'});
report.summary.mean_test_rmse = mean(test_rmse);
report.summary.std_test_rmse = std(test_rmse);
report.summary.mean_test_r2 = mean(test_r2);
report.summary.std_test_r2 = std(test_r2);
report.models = models;
report.options = options;
report.source = 'isymreg_cross_validate';

function isr = fold_config(isr,config_function,fold_data,options,physical_bounds,response_column)

isr = feval(config_function,isr);
isr.userdata.xtrain = fold_data.train(:,1:end-1);
isr.userdata.ytrain = fold_data.train(:,end);
isr.userdata.xval = fold_data.validation(:,1:end-1);
isr.userdata.yval = fold_data.validation(:,end);
isr.userdata.xtest = fold_data.test(:,1:end-1);
isr.userdata.ytest = fold_data.test(:,end);
isr.userdata.scaler = fold_data.scaler;
isr.userdata.raw_data = [fold_data.raw_train; fold_data.raw_validation; fold_data.raw_test];
isr.userdata.split.indices.train = 1:size(fold_data.raw_train,1);
validation_start = size(fold_data.raw_train,1) + 1;
validation_end = validation_start + size(fold_data.raw_validation,1) - 1;
isr.userdata.split.indices.validation = validation_start:validation_end;
isr.userdata.split.indices.test = validation_end + 1:size(isr.userdata.raw_data,1);
isr.fitness.constraints.output_bounds = ...
    (physical_bounds - fold_data.scaler.offset(response_column)) ./ ...
    fold_data.scaler.scale(response_column);
isr.runcontrol.pop_size = options.pop_size;
isr.runcontrol.num_gen = options.num_gen;
isr.runcontrol.runs = 1;
isr.runcontrol.timeout = options.timeout;
isr.runcontrol.quiet = true;
isr.runcontrol.verbose = 0;
isr.runcontrol.parallel.enable = logical(options.parallel);
isr.runcontrol.parallel.auto = false;
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.fitness.terminate = false;

function assignments = fold_assignments(sample_count,fold_count,seed)

random_state = rng;
restore_random_state = onCleanup(@() rng(random_state));
rng(seed,'twister');
order = randperm(sample_count);
assignments = zeros(sample_count,1);
assignments(order) = mod(0:sample_count - 1,fold_count) + 1;
clear restore_random_state

function options = complete_options(options)

defaults.folds = 5;
defaults.repeats = 2;
defaults.seed = 42;
defaults.validation_fraction = 0.15;
defaults.pop_size = 100;
defaults.num_gen = 25;
defaults.timeout = Inf;
defaults.parallel = false;
names = fieldnames(defaults);
for index = 1:numel(names)
    if ~isfield(options,names{index})
        options.(names{index}) = defaults.(names{index});
    end
end

validateattributes(options.folds,{'numeric'},{'scalar','integer','>=',2});
validateattributes(options.repeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(options.seed,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(options.validation_fraction,{'numeric'},{'scalar','>',0,'<',0.5});
validateattributes(options.pop_size,{'numeric'},{'scalar','integer','>=',2});
validateattributes(options.num_gen,{'numeric'},{'scalar','integer','positive'});
