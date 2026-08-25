function isr = isymreg_build_initial_population(isr)

population_size = isr.runcontrol.pop_size;
isr.pop = cell(population_size,1);
for population_index = 1:population_size
    isr.pop{population_index,1} = isymreg_generate_individual(isr);
end

end
