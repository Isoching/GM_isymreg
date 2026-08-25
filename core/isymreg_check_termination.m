function isr = isymreg_check_termination(isr)

if isr.fitness.terminate
    feasible_best = termination_candidate(isr);
    if feasible_best.available
        if isr.fitness.minimisation
            if feasible_best.fitness <= isr.fitness.terminate_value
                isr.state.terminate = true;
                isr.state.terminationReason = ['Fitness criterion acheived <= ' ...
                    num2str(isr.fitness.terminate_value)];
            end
        else
            if feasible_best.fitness >= isr.fitness.terminate_value
                isr.state.terminate = true;
                isr.state.terminationReason = ['Fitness criterion acheived >= ' ...
                    num2str(isr.fitness.terminate_value)];
            end
        end
    end
end

if ~isr.state.terminate && (isr.state.runTimeElapsed >= isr.runcontrol.timeout)
    isr.state.terminate = true;
    isr.state.terminationReason = ...
        ['Timeout >= ' num2str(isr.runcontrol.timeout) ' sec'];
end

end

function result = termination_candidate(isr)

result = struct('available',false,'fitness',[],'constraint_violation',Inf);
if isfield(isr,'results') && isfield(isr.results,'feasible_best') && ...
        isstruct(isr.results.feasible_best) && ...
        isscalar(isr.results.feasible_best)
    candidate = isr.results.feasible_best;
    if isfield(candidate,'available') && logical_scalar(candidate.available) && ...
            candidate.available && valid_fitness(candidate)
        violation = result_violation(candidate);
        if violation <= feasibility_tolerance(isr)
            result = candidate;
            result.constraint_violation = violation;
            return;
        end
    end
end
if has_population_constraints(isr) || ~isfield(isr,'results') || ...
        ~isfield(isr.results,'best') || ~valid_fitness(isr.results.best)
    return;
end
result = isr.results.best;
result.available = true;
result.constraint_violation = 0;

end

function value = has_population_constraints(isr)

value = isfield(isr,'fitness') && ...
    isfield(isr.fitness,'constraint_violation');

end

function value = valid_fitness(candidate)

value = isstruct(candidate) && isscalar(candidate) && ...
    isfield(candidate,'fitness') && isnumeric(candidate.fitness) && ...
    isscalar(candidate.fitness) && isreal(candidate.fitness) && ...
    isfinite(candidate.fitness);

end

function value = result_violation(candidate)

value = Inf;
if ~isfield(candidate,'constraint_violation')
    return;
end
constraint_violation = candidate.constraint_violation;
if isnumeric(constraint_violation) && isscalar(constraint_violation) && ...
        isreal(constraint_violation) && isfinite(constraint_violation) && ...
        constraint_violation >= 0
    value = double(constraint_violation);
end

end

function value = feasibility_tolerance(isr)

value = 1e-12;
if isfield(isr,'selection') && isfield(isr.selection,'environmental') && ...
        isfield(isr.selection.environmental,'feasibility_tolerance')
    candidate = isr.selection.environmental.feasibility_tolerance;
    if isnumeric(candidate) && isscalar(candidate) && isreal(candidate) && ...
            isfinite(candidate) && candidate >= 0
        value = double(candidate);
    end
end

end

function value = logical_scalar(candidate)

value = (islogical(candidate) || isnumeric(candidate)) && ...
    isscalar(candidate) && isreal(candidate) && isfinite(double(candidate)) && ...
    ismember(double(candidate),[0 1]);

end
