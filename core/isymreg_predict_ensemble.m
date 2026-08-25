function result = isymreg_predict_ensemble(ensemble,input_data,confidence,raw_scale)

if nargin < 3 || isempty(confidence)
    confidence = 0.95;
end
if nargin < 4 || isempty(raw_scale)
    raw_scale = ensemble_has_scaler(ensemble);
end

validateattributes(confidence,{'numeric'},{'scalar','real','finite','>',0,'<',1});
if ~(islogical(raw_scale) || isnumeric(raw_scale)) || ...
        ~isscalar(raw_scale) || ~isreal(raw_scale) || ...
        ~isfinite(double(raw_scale)) || ~ismember(double(raw_scale),[0 1])
    error('ISYMREG:InvalidScaleFlag','raw_scale must be a logical scalar.');
end
raw_scale = logical(raw_scale);
member_count = numel(ensemble.members);
if member_count < 1
    error('ISYMREG:EmptyEnsemble','The ensemble contains no trained models.');
end

prediction_tensor = [];
output_names = {};
for member_index = 1:member_count
    [member_prediction,~,member_model] = isymreg_predict( ...
        ensemble.members{member_index},input_data, ...
        ensemble.selectors{member_index},raw_scale);
    if member_index == 1
        prediction_tensor = zeros(size(member_prediction,1), ...
            size(member_prediction,2),member_count);
        output_names = member_model.output_names;
    elseif ~isequal(size(member_prediction),size(prediction_tensor(:,:,1)))
        error('ISYMREG:EnsembleOutputMismatch', ...
            'Every ensemble member must return the same output dimensions.');
    elseif ~isequal(member_model.output_names,output_names)
        error('ISYMREG:EnsembleOutputMismatch', ...
            'Every ensemble member must use the same output names.');
    end
    prediction_tensor(:,:,member_index) = member_prediction;
end

tail_probability = (1 - confidence) / 2;
result.mean = mean(prediction_tensor,3);
if member_count > 1
    result.standard_deviation = std(prediction_tensor,0,3);
else
    result.standard_deviation = zeros(size(prediction_tensor,1), ...
        size(prediction_tensor,2));
end
result.lower = empirical_quantile(prediction_tensor,tail_probability);
result.upper = empirical_quantile(prediction_tensor,1 - tail_probability);
result.member_prediction_tensor = prediction_tensor;
if size(prediction_tensor,2) == 1
    result.member_predictions = reshape( ...
        prediction_tensor,size(prediction_tensor,1),member_count);
else
    result.member_predictions = prediction_tensor;
end
result.confidence = confidence;
result.output_count = size(prediction_tensor,2);
result.output_names = output_names;
result.raw_scale = logical(raw_scale);

function value = ensemble_has_scaler(ensemble)

value = ~isempty(ensemble.members);
for member_index = 1:numel(ensemble.members)
    member = ensemble.members{member_index};
    value = value && isfield(member,'userdata') && ...
        isstruct(member.userdata) && isfield(member.userdata,'scaler');
end

function values = empirical_quantile(samples,probability)

ordered = sort(samples,3);
sample_count = size(ordered,3);
position = 1 + (sample_count - 1) * probability;
lower_index = floor(position);
upper_index = ceil(position);
weight = position - lower_index;
values = ordered(:,:,lower_index) .* (1 - weight) + ...
    ordered(:,:,upper_index) .* weight;
