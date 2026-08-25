function value = isymreg_is_regression_fitness(isr)

value = false;
if ~isfield(isr,'fitness') || ~isfield(isr.fitness,'fitfun') || ...
        isempty(isr.fitness.fitfun)
    return;
end

fitness_function = isr.fitness.fitfun;
if ischar(fitness_function)
    fitness_name = fitness_function;
elseif isstring(fitness_function) && isscalar(fitness_function)
    fitness_name = char(fitness_function);
elseif isa(fitness_function,'function_handle')
    fitness_name = func2str(fitness_function);
else
    return;
end
value = strncmpi(fitness_name,'regressmulti',12) || ...
    strcmpi(fitness_name,'isymreg_regression_fitness');

end
