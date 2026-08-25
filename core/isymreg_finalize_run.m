function isr = isymreg_finalize_run(isr)

if ~isr.runcontrol.quiet
    disp('Finalising run.')
end

isr.state.run_completed = true;
isr.info.stopTime = datestr(now,0);
isr.info.runTime = [num2str(isr.state.runTimeElapsed/60,2) ' min.'];
regression_model = isymreg_is_regression_fitness(isr);

if regression_model
    isr.fitness.r2train = zeros(isr.runcontrol.pop_size,1);
end
isr.fitness = remove_fields(isr.fitness,{'r2val','r2test'});

for population_index = 1:isr.runcontrol.pop_size
    isr.fitness.complexity(population_index,1) = ...
        isymreg_tree_complexity(isr.pop{population_index});
    isr.fitness.nodecount(population_index,1) = ...
        isymreg_tree_node_count(isr.pop{population_index});
    if ~regression_model || ~isfinite(isr.fitness.values(population_index))
        continue;
    end
    try
        score = isymreg_evaluate_partition(isr,population_index,'train','analysis');
        if score.available
            isr.fitness.r2train(population_index,1) = score.metrics.r2;
        end
    catch
        isr.fitness.r2train(population_index,1) = 0;
    end
end

isr.results.best = remove_fields(isr.results.best, ...
    {'r2val','valfitness','r2test','testfitness'});
if regression_model && isfield(isr.results.best,'individual') && ...
        ~isempty(isr.results.best.individual)
    try
        score = isymreg_evaluate_partition(isr,isr.results.best,'train','analysis');
        isr.results.best.r2train = score.metrics.r2;
        isr.results.best.trainrmse = score.metrics.rmse;
        isr.results.best.signature = isymreg_model_signature( ...
            isr.results.best.individual,isr.results.best.returnvalues,isr);
    catch
        isr.results.best.r2train = 0;
    end
end
isr.results.best = orderfields(isr.results.best);

isr.results.history.bestfitness = isr.results.history.bestfitness(1:isr.state.count);
isr.results.history.meanfitness = isr.results.history.meanfitness(1:isr.state.count);
isr.results.history.std_devfitness = isr.results.history.std_devfitness(1:isr.state.count);
if isfield(isr.results.history,'valfitness')
    isr.results.history = rmfield(isr.results.history,'valfitness');
end

warning(isr.info.log0state.state,'MATLAB:log:logOfZero');
isr.info = rmfield(isr.info,'log0state');
if isfield(isr.runcontrol,'cache') && isstruct(isr.runcontrol.cache)
    [~,~,cache_stats] = isymreg_evaluation_cache( ...
        'stats','',[],isr.runcontrol.cache.max_gene_bytes);
    isr.results.cache = struct('gene_outputs',cache_stats, ...
        'scope','current MATLAB process or worker');
end
if isr.runcontrol.usecache && isfield(isr.fitness,'cache')
    isr.fitness = rmfield(isr.fitness,'cache');
end

if ~isr.runcontrol.quiet
    disp(['ISYMREG run complete in ' isr.info.runTime]);
    disp(['Best fitness achieved: ' num2str(isr.results.best.fitness)]);
    disp('-----------------------------------------------------------');
end

isr = orderfields(isr);
isr.source = 'isymreg_run';

end

function value = remove_fields(value,names)

present = names(isfield(value,names));
if ~isempty(present)
    value = rmfield(value,present);
end

end
