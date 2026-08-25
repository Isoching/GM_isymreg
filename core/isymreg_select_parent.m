function ID = isymreg_select_parent(isr)

if isfield(isr.selection,'environmental') && ...
        isr.selection.environmental.enable && ...
        isfield(isr.fitness,'pareto_rank') && ...
        numel(isr.fitness.pareto_rank) == numel(isr.pop)
    ID = select_environmental_parent(isr);
    return;
end

if rand >= isr.selection.tournament.p_pareto

    tour_ind = ceil(rand(isr.selection.tournament.size,1)*isr.runcontrol.pop_size);

    tour_fitness = isr.fitness.values(tour_ind);

    if isr.fitness.minimisation
        bestfitness = min(tour_fitness);
    else
        bestfitness = max(tour_fitness);
    end

    bestfitness_tour_ind = find(tour_fitness == bestfitness);
    number_of_best = numel(bestfitness_tour_ind);

    if number_of_best > 1

        if isr.selection.tournament.lex_pressure

            tcomps = isr.fitness.complexity(tour_ind(bestfitness_tour_ind));

            [~,min_ind] = min(tcomps);
            bestfitness_tour_ind = bestfitness_tour_ind(min_ind);

        else

            bestfitness_tour_ind = bestfitness_tour_ind(ceil(rand*number_of_best));

        end
    end

    ID = tour_ind(bestfitness_tour_ind);

else

    tour_ind = ceil(rand(isr.selection.tournament.size,1)*isr.runcontrol.pop_size);

    tour_fitness = isr.fitness.values(tour_ind);

    tour_comp  = isr.fitness.complexity(tour_ind);

    if isr.fitness.minimisation
        mo = [tour_fitness tour_comp];
    else
        mo = [ (-1 *tour_fitness) tour_comp];
    end

    infs= isinf(mo(:,1));
    mo(infs,:)=[];
    if isempty(mo)
        ID = isymreg_select_parent(isr);
        return;
    end

    tour_ind(infs,:)=[];

    [rank,crowding_distance] = isymreg_pareto_sort(mo);
    best_rank = min(rank);
    candidates = find(rank == best_rank);
    candidate_crowding = crowding_distance(candidates);
    best_crowding = max(candidate_crowding);
    candidates = candidates(candidate_crowding == best_crowding);
    selected = candidates(randi(numel(candidates)));
    ID = tour_ind(selected);
end

end

function selected_index = select_environmental_parent(isr)

pool = parent_pool(isr);
tournament_size = isr.selection.tournament.size;
tournament = pool(randi(numel(pool),tournament_size,1));
rank = reshape(double(isr.fitness.pareto_rank(tournament)),[],1);
rank(~isfinite(rank)) = Inf;
crowding = reshape(double(isr.fitness.crowding_distance(tournament)),[],1);
crowding(isnan(crowding)) = -Inf;
violation = zeros(tournament_size,1);
if isfield(isr.fitness,'constraint_violation') && ...
        numel(isr.fitness.constraint_violation) == numel(isr.pop)
    violation = reshape(double(isr.fitness.constraint_violation(tournament)),[],1);
    violation(~isfinite(violation)) = Inf;
end
feasible = violation <= isr.selection.environmental.feasibility_tolerance;
fitness = reshape(double(isr.fitness.values(tournament)),[],1);
if ~isr.fitness.minimisation
    fitness = -fitness;
end
fitness(~isfinite(fitness)) = Inf;
complexity = reshape(double(isr.fitness.complexity(tournament)),[],1);
complexity(~isfinite(complexity)) = Inf;
keys = [~feasible rank -crowding violation fitness complexity rand(tournament_size,1)];
[~,order] = sortrows(keys,1:size(keys,2));
selected_index = tournament(order(1));

end

function pool = parent_pool(isr)

pool = (1:numel(isr.pop))';
if ~isfield(isr,'state') || ~isstruct(isr.state) || ...
        ~isfield(isr.state,'active_parent_pool') || ...
        isempty(isr.state.active_parent_pool)
    return;
end
candidate = isr.state.active_parent_pool;
if islogical(candidate) && numel(candidate) == numel(isr.pop)
    candidate = find(candidate);
end
if isnumeric(candidate) && isvector(candidate) && ...
        all(isfinite(candidate(:))) && all(candidate(:) >= 1) && ...
        all(candidate(:) <= numel(isr.pop)) && all(mod(candidate(:),1) == 0)
    pool = unique(double(candidate(:)),'stable');
end

end
