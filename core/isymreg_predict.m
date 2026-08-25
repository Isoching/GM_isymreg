function [prediction,gene_outputs,model] = isymreg_predict(isr,input_data,selector,raw_scale)

if nargin < 3 || isempty(selector)
    if isfield(isr.results,'selected')
        selector = 'selected';
    elseif isfield(isr.results,'valbest')
        selector = 'valbest';
    else
        selector = 'best';
    end
end

if nargin < 4 || isempty(raw_scale)
    raw_scale = isfield(isr.userdata,'scaler');
end

validateattributes(input_data,{'numeric'},{'2d','real','finite','nonempty'});

model = isymreg_resolve_model(isr,selector);
model_input = input_data;
if raw_scale
    if ~isfield(isr.userdata,'scaler')
        error('ISYMREG:MissingScaler','Raw-scale prediction requires isr.userdata.scaler.');
    end
    model_input = isymreg_apply_scaler(input_data,isr.userdata.scaler,1:size(input_data,2));
end

try
    [gene_outputs,~] = isymreg_evaluate_genes(isr,model.evaluation_strings,model_input, ...
        struct('expression_format','decoded','cache_namespace','prediction'));
catch exception
    if startsWith(exception.identifier,'ISYMREG:')
        error('ISYMREG:InvalidPrediction', ...
            'The selected symbolic model could not be evaluated: %s',exception.message);
    end
    rethrow(exception);
end

prediction = gene_outputs * model.coefficients;
if raw_scale
    response_columns = resolve_response_columns( ...
        isr.userdata.scaler,model.output_count,size(input_data,2));
    prediction = isymreg_inverse_scaler( ...
        prediction,isr.userdata.scaler,response_columns);
end

function columns = resolve_response_columns(scaler,output_count,input_count)

if isfield(scaler,'response_columns') && ~isempty(scaler.response_columns)
    columns = scaler.response_columns;
elseif isfield(scaler,'output_columns') && ~isempty(scaler.output_columns)
    columns = scaler.output_columns;
else
    columns = (scaler.columns-output_count+1):scaler.columns;
end
if ~isnumeric(columns) || ~isvector(columns) || numel(columns) ~= output_count || ...
        any(~isfinite(columns)) || any(columns < 1) || ...
        any(mod(columns,1) ~= 0) || any(columns > scaler.columns)
    error('ISYMREG:ScalerDimensionMismatch', ...
        'The scaler must identify one response column per model output.');
end
columns = reshape(columns,1,[]);
if ~isfield(scaler,'response_columns') && ~isfield(scaler,'output_columns') && ...
        scaler.columns < input_count+output_count
    error('ISYMREG:ScalerDimensionMismatch', ...
        'The scaler does not contain enough input and response columns.');
end
