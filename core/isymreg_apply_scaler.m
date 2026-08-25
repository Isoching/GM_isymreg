function scaled_data = isymreg_apply_scaler(data,scaler,column_indices)

if nargin < 3 || isempty(column_indices)
    column_indices = 1:size(data,2);
end

validateattributes(data,{'numeric'},{'2d','real','finite'});
validateattributes(column_indices,{'numeric'},{'vector','integer','positive'});

if size(data,2) ~= numel(column_indices) || any(column_indices > scaler.columns)
    error('ISYMREG:ScalerDimensionMismatch','The data columns do not match the requested scaler columns.');
end

scaled_data = (data - scaler.offset(column_indices)) ./ scaler.scale(column_indices);
