function varargout = regressmulti_fitfun_validate(varargin)

[varargout{1:nargout}] = isymreg_validate_regression_model(varargin{:});

end
