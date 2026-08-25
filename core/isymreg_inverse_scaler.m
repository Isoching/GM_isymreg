function data = isymreg_inverse_scaler(scaled_data,scaler,column_indices)

if nargin < 3 || isempty(column_indices)
    column_indices = 1:size(scaled_data,2);
end

validateattributes(scaled_data,{'numeric'},{'2d','real','finite'});
validateattributes(column_indices,{'numeric'},{'vector','integer','positive'});

if size(scaled_data,2) ~= numel(column_indices) || any(column_indices > scaler.columns)
    error('ISYMREG:ScalerDimensionMismatch','The data columns do not match the requested scaler columns.');
end

data = scaled_data .* scaler.scale(column_indices) + scaler.offset(column_indices);
