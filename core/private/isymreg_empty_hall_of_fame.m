function hall_of_fame = isymreg_empty_hall_of_fame(isr)

enabled = true;
max_entries = Inf;
if isfield(isr,'selection') && isfield(isr.selection,'hall_of_fame')
    settings = isr.selection.hall_of_fame;
    if isfield(settings,'enabled')
        enabled = logical(settings.enabled);
    end
    if isfield(settings,'max_entries')
        max_entries = double(settings.max_entries);
    end
end

model = struct('encoded_genes',{{}},'evaluation_strings',{{}},'coefficients',[], ...
    'selector','hall_of_fame','source','hall_of_fame','population_index',[], ...
    'output_name','','output_names',{{}},'output_count',1, ...
    'input_count',0,'input_names',{{}},'used_input_indices',[], ...
    'used_input_names',{{}},'output_metadata',struct,'input_metadata',struct);
validation = struct('available',false,'rmse',Inf,'r2',NaN,'mse',Inf, ...
    'sse',Inf,'mae',Inf,'maxe',Inf,'r',NaN,'aggregate',struct, ...
    'per_output',struct,'output_count',0,'output_names',{{}}, ...
    'output_weights',[],'output_scale',[],'message','Not evaluated.');
provenance = struct('run',0,'generation',0,'population_index',0);
entry = struct('signature','','canonical_identity','','model',model,'training_fitness',Inf, ...
    'complexity',Inf,'node_count',Inf,'base_constraint_violation',0, ...
    'complexity_constraint_violation',0,'complexity_constraint_limit',Inf, ...
    'constraint_violation',0, ...
    'physical',struct,'validation',validation,'provenance',provenance);

hall_of_fame.version = 1;
hall_of_fame.enabled = enabled;
hall_of_fame.max_entries = max_entries;
hall_of_fame.entries = repmat(entry,0,1);
hall_of_fame.total_seen = 0;
hall_of_fame.valid_seen = 0;
hall_of_fame.unique_seen = 0;
hall_of_fame.duplicate_count = 0;
hall_of_fame.truncated = false;

end
