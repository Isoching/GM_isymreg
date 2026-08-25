function scaler = isymreg_fit_scaler(training_data)

validateattributes(training_data,{'numeric'},{'2d','real','finite','nonempty'});

scale = max(abs(training_data),[],1);
scale(scale <= eps) = 1;

scaler.method = 'training-max-absolute';
scaler.offset = zeros(1,size(training_data,2));
scaler.scale = scale;
scaler.columns = size(training_data,2);
