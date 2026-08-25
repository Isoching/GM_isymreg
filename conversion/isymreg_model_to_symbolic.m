function [symObj,cellsymObj] = isymreg_model_to_symbolic(isr,ID,fastMode,useAlias)

symObj = [];cellsymObj = [];

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if nargin < 2
    disp('Usage: symbolic_model = isymreg_model_to_symbolic(isr,selector)');
    return;
end

if nargin < 3|| isempty(fastMode)
    fastMode = false;
end

if nargin < 4|| isempty(useAlias)
    useAlias = false;
end

if isnumeric(ID) && ( ID < 1 || ID > numel(isr.pop) )
    error('The supplied numerical model indentifier ID is not valid.');
end

if ~isymreg_is_regression_fitness(isr)
    error('isymreg_model_to_symbolic supports multigene symbolic regression models only.');
end

try
    [symObj, cellsymObj] = isymreg_format_model(isr,ID,[],true,fastMode,useAlias);
catch exception
    error('ISYMREG:SymbolicConversionFailed', ...
        'Could not create symbolic objects for this model: %s',exception.message);
end
