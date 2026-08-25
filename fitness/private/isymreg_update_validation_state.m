function isr = isymreg_update_validation_state(isr,validation_fitness)

if ~isr.state.init_val
    isr.results.history.valfitness = zeros(isr.runcontrol.num_gen,1);
    isr.results.valbest = isr.results.best;
    isr.results.valbest.valfitness = validation_fitness;
    isr.state.init_val = true;
end

isr.results.best.valfitness = validation_fitness;
isr.results.history.valfitness(isr.state.count,1) = validation_fitness;

if isr.fitness.complexityMeasure
    current_complexity = isr.results.best.complexity;
    best_complexity = isr.results.valbest.complexity;
else
    current_complexity = isr.results.best.nodecount;
    best_complexity = isr.results.valbest.nodecount;
end

if validation_fitness < isr.results.valbest.valfitness || ...
        (validation_fitness == isr.results.valbest.valfitness && current_complexity < best_complexity)
    isr.results.valbest = isr.results.best;
    isr.results.valbest.valfitness = validation_fitness;
    isr.results.valbest.foundatgen = isr.state.count-1;
end

end
