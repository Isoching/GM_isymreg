function [rank,crowding_distance,fronts,feasible,violation] = ...
        isymreg_constrained_pareto_sort(objectives,violation,options)

if nargin < 2 || isempty(violation)
    violation = zeros(size(objectives,1),1);
end
if nargin < 3 || isempty(options)
    options = struct;
elseif isnumeric(options) && isscalar(options)
    options = struct('feasibility_tolerance',options);
end
if ~isnumeric(objectives) || ~ismatrix(objectives) || isempty(objectives) || ...
        ~isreal(objectives)
    error('ISYMREG:InvalidObjectiveMatrix','Objectives must be a nonempty real numeric matrix.');
end
individual_count = size(objectives,1);
if ~isnumeric(violation) || ~isvector(violation) || ...
        numel(violation) ~= individual_count || ~isreal(violation)
    error('ISYMREG:ViolationSizeMismatch','Constraint violation must contain one real value per candidate.');
end
if ~isstruct(options) || ~isscalar(options)
    error('ISYMREG:InvalidParetoOptions','Pareto options must be a scalar structure.');
end
tolerance = option_value(options,'feasibility_tolerance',1e-12);
validateattributes(tolerance,{'numeric'},{'scalar','real','finite','nonnegative'});

objectives = double(objectives);
violation = max(0,double(violation(:)));
invalid_objectives = any(~isfinite(objectives),2);
violation(~isfinite(violation) | invalid_objectives) = Inf;
sanitized_objectives = objectives;
sanitized_objectives(~isfinite(sanitized_objectives)) = 0;
feasible = violation <= tolerance & ~invalid_objectives;

dominated = cell(individual_count,1);
domination_count = zeros(individual_count,1);
rank = Inf(individual_count,1);
for first_index = 1:individual_count
    for second_index = first_index+1:individual_count
        first_dominates = constrained_dominates(first_index,second_index, ...
            sanitized_objectives,violation,feasible,tolerance);
        second_dominates = constrained_dominates(second_index,first_index, ...
            sanitized_objectives,violation,feasible,tolerance);
        if first_dominates
            dominated{first_index}(end+1) = second_index;
            domination_count(second_index) = domination_count(second_index)+1;
        elseif second_dominates
            dominated{second_index}(end+1) = first_index;
            domination_count(first_index) = domination_count(first_index)+1;
        end
    end
end

fronts = cell(0,1);
fronts{1,1} = reshape(find(domination_count == 0),1,[]);
rank(fronts{1}) = 1;
front_index = 1;
while ~isempty(fronts{front_index})
    next_front = [];
    current_front = fronts{front_index};
    for position = 1:numel(current_front)
        first_index = current_front(position);
        dominated_indices = dominated{first_index};
        for dominated_index = dominated_indices
            domination_count(dominated_index) = domination_count(dominated_index)-1;
            if domination_count(dominated_index) == 0
                rank(dominated_index) = front_index+1;
                next_front(end+1) = dominated_index;
            end
        end
    end
    if isempty(next_front)
        break;
    end
    front_index = front_index+1;
    fronts{front_index,1} = unique(next_front,'stable');
end

crowding_distance = zeros(individual_count,1);
for front_index = 1:numel(fronts)
    front = fronts{front_index};
    if all(feasible(front))
        crowding_values = sanitized_objectives(front,:);
    else
        front_violation = finite_violation(violation(front));
        crowding_values = [front_violation sanitized_objectives(front,:)];
    end
    crowding_distance(front) = front_crowding(crowding_values,front);
end

end

function value = constrained_dominates(first_index,second_index,objectives, ...
        violation,feasible,tolerance)

if feasible(first_index) && ~feasible(second_index)
    value = true;
    return;
end
if ~feasible(first_index) && feasible(second_index)
    value = false;
    return;
end
if ~feasible(first_index) && ~feasible(second_index)
    value = violation(first_index) < violation(second_index)-tolerance;
    return;
end
first = objectives(first_index,:);
second = objectives(second_index,:);
value = all(first <= second) && any(first < second);

end

function values = finite_violation(values)

finite_values = values(isfinite(values));
if isempty(finite_values)
    values(:) = 1;
    return;
end
replacement = max(finite_values)+max(1,abs(max(finite_values)));
values(~isfinite(values)) = replacement;

end

function distance = front_crowding(values,indices)

front_size = size(values,1);
distance = zeros(front_size,1);
if front_size <= 2
    distance(:) = Inf;
    return;
end
for objective_index = 1:size(values,2)
    objective_values = values(:,objective_index);
    scale = max(abs(objective_values));
    if isfinite(scale) && scale > 1
        objective_values = objective_values/scale;
    end
    [ordered,order] = sortrows([objective_values indices(:)],[1 2]);
    ordered_values = ordered(:,1);
    value_range = ordered_values(end)-ordered_values(1);
    if ~isfinite(value_range) || value_range <= eps(max(1,max(abs(ordered_values))))
        continue;
    end
    distance(order([1 end])) = Inf;
    for position = 2:front_size-1
        record_index = order(position);
        if ~isinf(distance(record_index))
            distance(record_index) = distance(record_index)+ ...
                (ordered_values(position+1)-ordered_values(position-1))/value_range;
        end
    end
end

end

function value = option_value(options,name,default_value)

if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end

end
