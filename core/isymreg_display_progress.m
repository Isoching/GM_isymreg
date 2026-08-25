function isymreg_display_progress(isr)

if  ~isr.runcontrol.verbose || isr.runcontrol.quiet || ...
        mod(isr.state.count-1,isr.runcontrol.verbose)
    return
end

gen = isr.state.count - 1;

if isr.runcontrol.runs > 1  && gen == 0
   disp(['Run ' int2str(isr.state.run) ' of ' int2str(isr.runcontrol.runs)]);
end

disp(['Generation ' num2str(gen)]);
disp(['Best fitness:    ' num2str(isr.results.best.fitness)]);
disp(['Mean fitness:    ' num2str(isr.state.meanfitness)]);

if isr.fitness.complexityMeasure
    disp(['Best complexity: ' num2str(isr.results.best.complexity)]);
else
    disp(['Best node count: ' num2str(isr.results.best.nodecount)]);
end

if isr.runcontrol.showBestInputs
    hitvec = isymreg_model_input_frequency(isr,'best');
    inputs = num2str(find(hitvec));
    inputs = strtrim(cellstr(inputs));
    pat = '(\d+)';
    inputs = regexprep(inputs,pat,'x$1 ');
    inputs = [inputs{:}];
    disp(['Inputs in best individual: ' inputs]);
end

if isr.runcontrol.showValBestInputs && isfield(isr.userdata,'xval') ...
        && ~isempty(isr.userdata.xval) && isfield(isr.results,'valbest')
    hitvec = isymreg_model_input_frequency(isr,'valbest');
    inputs = num2str(find(hitvec));
    inputs = strtrim(cellstr(inputs));
    pat='(\d+)';
    inputs = regexprep(inputs,pat,'x$1 ');
    inputs = [inputs{:}];
    disp(['Inputs in best validation individual: ' inputs]);
end

disp(' ');