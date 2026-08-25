function f = isymreg_model_to_function(isr,ID)

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if nargin < 2
    disp('Usage: model_function = isymreg_model_to_function(isr,selector)');
    return;
end

if isnumeric(ID) && ( ID < 1 || ID > numel(isr.pop) )
    error('The supplied numerical model indentifier ID is not valid.');
end

if ~isymreg_is_regression_fitness(isr)
    error('isymreg_model_to_function supports multigene symbolic regression models only.');
end

if isr.nodes.adf.use, isymreg_assign_adf(isr); end

s = isymreg_model_to_symbolic(isr,ID);

if isempty(s)
    error('Not a valid model ID or model selector');
end

f = matlabFunction(s);

if isr.nodes.adf.use
    isymreg_assign_adf(isr);
    f = func2str(f);
    f = eval(f);
end
