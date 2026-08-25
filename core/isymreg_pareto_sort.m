function [rank,crowding_distance,fronts] = isymreg_pareto_sort(objectives)

validateattributes(objectives,{'numeric'},{'2d','real','finite','nonempty'});

individual_count = size(objectives,1);
dominated = cell(individual_count,1);
domination_count = zeros(individual_count,1);
rank = Inf(individual_count,1);

for first = 1:individual_count
    for second = first + 1:individual_count
        first_dominates = dominates(objectives(first,:),objectives(second,:));
        second_dominates = dominates(objectives(second,:),objectives(first,:));
        if first_dominates
            dominated{first}(end + 1) = second;
            domination_count(second) = domination_count(second) + 1;
        elseif second_dominates
            dominated{second}(end + 1) = first;
            domination_count(first) = domination_count(first) + 1;
        end
    end
end

fronts = cell(0,1);
fronts{1} = find(domination_count == 0)';
rank(fronts{1}) = 1;
front_index = 1;

while ~isempty(fronts{front_index})
    next_front = [];
    for first = fronts{front_index}
        for second = dominated{first}
            domination_count(second) = domination_count(second) - 1;
            if domination_count(second) == 0
                rank(second) = front_index + 1;
                next_front(end + 1) = second;
            end
        end
    end
    if isempty(next_front)
        break
    end
    front_index = front_index + 1;
    fronts{front_index} = unique(next_front,'stable');
end

crowding_distance = zeros(individual_count,1);
for index = 1:numel(fronts)
    front = fronts{index};
    front_size = numel(front);
    if front_size <= 2
        crowding_distance(front) = Inf;
        continue
    end

    for objective_index = 1:size(objectives,2)
        values = objectives(front,objective_index);
        [ordered_values,order] = sort(values);
        ordered_front = front(order);
        crowding_distance(ordered_front([1 end])) = Inf;
        value_range = ordered_values(end) - ordered_values(1);
        if value_range <= eps
            continue
        end
        for position = 2:front_size - 1
            individual = ordered_front(position);
            if ~isinf(crowding_distance(individual))
                crowding_distance(individual) = crowding_distance(individual) + ...
                    (ordered_values(position + 1) - ordered_values(position - 1)) / value_range;
            end
        end
    end
end

function result = dominates(first,second)

result = all(first <= second) && any(first < second);
