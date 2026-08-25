function rank_one = isymreg_pareto_rank_one(objectives)

rank = isymreg_pareto_sort(objectives);
rank_one = double(rank == 1);
