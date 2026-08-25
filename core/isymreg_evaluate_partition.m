function result = isymreg_evaluate_partition(isr,selector,partition_key,purpose)

if nargin < 4 || isempty(purpose)
    purpose = 'analysis';
end
if isstring(partition_key) && isscalar(partition_key)
    partition_key = char(partition_key);
end
if isstring(purpose) && isscalar(purpose)
    purpose = char(purpose);
end
partition_key = lower(strtrim(partition_key));
purpose = lower(strtrim(purpose));

if strcmp(partition_key,'test')
    error('ISYMREG:TestPartitionLocked', ...
        'Test data are evaluated once by final model selection and exposed only through the stored audit.');
elseif strcmp(partition_key,'validation') && ~ismember(purpose,{'model_selection','analysis'})
    error('ISYMREG:InvalidEvaluationPurpose','The validation evaluation purpose is invalid.');
elseif ~ismember(partition_key,{'train','validation','test'})
    error('ISYMREG:UnknownDatasetPartition','Unknown dataset partition: %s.',partition_key);
end

partitions = isymreg_dataset_partitions(isr,partition_key);
partition_index = find(strcmp({partitions.key},partition_key),1);
partition = partitions(partition_index);
result = empty_result(partition_key,partition.message);
if ~partition.available
    return;
end

model = isymreg_resolve_model(isr,selector);
[design_matrix,gene_outputs] = ...
    isymreg_evaluate_genes(isr,model.evaluation_strings,partition.inputs, ...
    struct('partition',partition_key,'expression_format','decoded'));
prediction = design_matrix*model.coefficients;
output_options = isymreg_regression_output_options( ...
    isr,size(partition.response,2));
metrics = isymreg_regression_metrics( ...
    partition.response,prediction,output_options);

result.available = true;
result.message = '';
result.metrics = metrics;
result.prediction = prediction;
result.design_matrix = design_matrix;
result.gene_outputs = gene_outputs;
result.model_signature = isymreg_model_signature(model.encoded_genes,model.coefficients,isr);

end

function result = empty_result(partition_key,message)

metrics = struct('r2',NaN,'rmse',Inf,'mse',Inf,'sse',Inf,'mae',Inf, ...
    'maxe',Inf,'err',[]);
result = struct('partition',partition_key,'available',false,'message',message, ...
    'metrics',metrics,'prediction',[],'design_matrix',[],'gene_outputs',[], ...
    'model_signature','');

end
