function metrics = isymreg_regression_metrics(actual,predicted,options)

if nargin < 3 || isempty(options)
    options = struct;
end
[actual,predicted] = normalize_arrays(actual,predicted,options);
output_count = size(actual,2);
output_options = isymreg_regression_output_options( ...
    struct,output_count,options);

residuals = actual-predicted;
squared_errors = residuals.^2;
sse = sum(squared_errors,1);
mse = mean(squared_errors,1);
rmse = sqrt(mse);
mae = mean(abs(residuals),1);
maxe = max(abs(residuals),[],1);
r2 = zeros(1,output_count);
correlation = NaN(1,output_count);

for output_index = 1:output_count
    centered = actual(:,output_index)-mean(actual(:,output_index));
    total_variation = sum(centered.^2);
    if total_variation == 0
        if sse(output_index) == 0
            r2(output_index) = 1;
        else
            r2(output_index) = -Inf;
        end
    else
        r2(output_index) = 1-sse(output_index)/total_variation;
    end
    if size(actual,1) > 1
        values = corrcoef(actual(:,output_index),predicted(:,output_index));
        correlation(output_index) = values(1,2);
    end
end

weights = output_options.output_weights;
scale = output_options.output_scale;
active = weights > 0;
aggregate_mse = sum(weights.*(mse./(scale.^2)));
aggregate_rmse = sqrt(aggregate_mse);
aggregate_sse = sum(weights.*(sse./(scale.^2)));
aggregate_mae = sum(weights.*(mae./scale));
aggregate_maxe = max(maxe(active)./scale(active));
aggregate_r2 = sum(weights(active).*r2(active));
aggregate_r = sum(weights(active).*correlation(active));

metrics.r2 = aggregate_r2;
metrics.rmse = aggregate_rmse;
metrics.mse = aggregate_mse;
metrics.sse = aggregate_sse;
metrics.mae = aggregate_mae;
metrics.maxe = aggregate_maxe;
metrics.err = residuals;
metrics.r = aggregate_r;
metrics.aggregate = struct('r2',aggregate_r2,'rmse',aggregate_rmse, ...
    'mse',aggregate_mse,'sse',aggregate_sse,'mae',aggregate_mae, ...
    'maxe',aggregate_maxe,'r',aggregate_r);
metrics.per_output = struct('r2',r2,'rmse',rmse,'mse',mse,'sse',sse, ...
    'mae',mae,'maxe',maxe,'err',residuals,'r',correlation, ...
    'names',{output_options.output_names});
metrics.output_count = output_count;
metrics.output_names = output_options.output_names;
metrics.output_weights = weights;
metrics.output_scale = scale;

end

function [actual,predicted] = normalize_arrays(actual,predicted,options)

if ~isnumeric(actual) || ~isnumeric(predicted) || ...
        isempty(actual) || isempty(predicted) || ...
        ~isreal(actual) || ~isreal(predicted) || ...
        any(~isfinite(actual(:))) || any(~isfinite(predicted(:)))
    error('ISYMREG:InvalidRegressionMetrics', ...
        'Actual and predicted values must be nonempty real numeric arrays.');
end
explicit_output_count = [];
if isfield(options,'output_count') && ~isempty(options.output_count)
    explicit_output_count = options.output_count;
end
preserve_row_outputs = ~isempty(explicit_output_count) && ...
    explicit_output_count > 1 && size(actual,1) == 1 && ...
    size(actual,2) == explicit_output_count && isequal(size(actual),size(predicted));
if isvector(actual) && isvector(predicted) && ...
        numel(actual) == numel(predicted) && ~preserve_row_outputs
    actual = actual(:);
    predicted = predicted(:);
elseif ~isequal(size(actual),size(predicted)) || ~ismatrix(actual)
    error('ISYMREG:InvalidRegressionMetrics', ...
        'Actual and predicted arrays must have matching observation and output dimensions.');
end

end
