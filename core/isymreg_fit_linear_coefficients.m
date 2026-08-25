function coefficients = isymreg_fit_linear_coefficients(design_matrix,response,lambda)

if nargin < 3 || isempty(lambda)
    lambda = 0;
end

validate_linear_system(design_matrix,response,lambda);

parameter_count = size(design_matrix,2);
if lambda > 0
    penalty = eye(parameter_count);
    penalty(1,1) = 0;
    augmented_matrix = [design_matrix; sqrt(lambda) * penalty];
    augmented_response = [response; zeros(parameter_count,size(response,2))];
    coefficients = solve_full_rank_or_minimum_norm( ...
        augmented_matrix,augmented_response);
elseif exist('lsqminnorm','builtin') || exist('lsqminnorm','file')
    coefficients = lsqminnorm(design_matrix,response);
else
    coefficients = design_matrix \ response;
end

end

function coefficients = solve_full_rank_or_minimum_norm(design_matrix,response)

normal_matrix = design_matrix'*design_matrix;
stable = all(isfinite(normal_matrix(:)));
if stable
    reciprocal_condition = rcond(normal_matrix);
    stable = isfinite(reciprocal_condition) && reciprocal_condition > eps;
end
if stable
    coefficients = design_matrix\response;
elseif exist('lsqminnorm','builtin') || exist('lsqminnorm','file')
    coefficients = lsqminnorm(design_matrix,response);
else
    coefficients = pinv(design_matrix)*response;
end

end

function validate_linear_system(design_matrix,response,lambda)

valid_design = isnumeric(design_matrix) && ismatrix(design_matrix) && ...
    ~isempty(design_matrix) && isreal(design_matrix) && ...
    all(isfinite(design_matrix(:)));
if ~valid_design
    error('ISYMREG:InvalidLinearDesign', ...
        'The regression design matrix must be a nonempty finite real numeric matrix.');
end
valid_response = isnumeric(response) && ismatrix(response) && ...
    ~isempty(response) && isreal(response) && ...
    size(response,1) == size(design_matrix,1) && ...
    all(isfinite(response(:)));
if ~valid_response
    error('ISYMREG:InvalidLinearResponse', ...
        'The regression response must be finite, real, nonempty, and row-aligned with the design matrix.');
end
valid_lambda = isnumeric(lambda) && isscalar(lambda) && isreal(lambda) && ...
    isfinite(lambda) && lambda >= 0;
if ~valid_lambda
    error('ISYMREG:InvalidRegularisation', ...
        'The regression regularisation parameter must be a finite nonnegative scalar.');
end

end
