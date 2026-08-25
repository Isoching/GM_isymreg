function hvec = isymreg_population_input_frequency(isr,R2thresh,complexityThresh)

if nargin < 1
    disp('Usage: frequencies = isymreg_population_input_frequency(isr)');

    if nargout > 0
        hvec = [];
    end

    return
end

if nargout < 1
    graph = true;
else
    graph = false;
end

if nargin < 3
    complexityThresh = Inf;
end

if nargin < 2
    R2thresh = 0.6;
    top_frac = 0.05;
end

if R2thresh <= 0 || R2thresh > 1
    error('Supplied R^2 threshold must be greater than zero and less than or equal to 1.');
end

if complexityThresh < 1
    error('Complexity/nodecount threshold must be greater than zero.');
end

numx = isr.nodes.inputs.num_inp;
hitvec = zeros(1,numx);

if isfield(isr.userdata,'name') && ~isempty(isr.userdata.name)
    setname = ['Data: ' isr.userdata.name];
else
    setname = '';
end

if isymreg_is_regression_fitness(isr)

    inds = (isr.fitness.r2train >= R2thresh) & (isr.fitness.complexity <= complexityThresh);
    numModels = sum(inds);

    if numModels == 0
        disp(['No models matching the supplied criteria (R2 >= ' num2str(R2thresh)...
            ', complexity <= ' num2str(complexityThresh) ') were found.']);
        hitvec = [];
        return
    end

    inds2scan = find(inds);
    num2scan = numel(inds2scan);

    if num2scan > 200
        disp('Please wait, scanning models ...');
    end

    for i=1:num2scan
        model = isr.pop{inds2scan(i)};
        hitvec = hitvec + isymreg_scan_gene_inputs(model,numx);
    end

    if ~isinf(complexityThresh)
        if isr.fitness.complexityMeasure
            endstr = [' and complexity <= ' num2str(complexityThresh) '.'];
        else
            endstr = [' and node count <= ' num2str(complexityThresh) '.'];
        end
    else
        endstr = '.';
    end
    titlestr = {setname,['Input frequency in ' num2str(numModels) ' models (from ' num2str(isr.runcontrol.pop_size) ') with R^2 >= ' num2str(R2thresh) endstr]};

else

    num2process = ceil(top_frac*isr.runcontrol.pop_size);

    [~,sort_ind] = sort(isr.fitness.values);
    sort_ind = sort_ind(1:num2process);

    if ~isr.fitness.minimisation
        sort_ind = flipud(sort_ind);
    end

    for i=1:num2process
        model = isr.pop{sort_ind(i)};
        hitvec = hitvec + isymreg_scan_gene_inputs(model,numx);
    end
    titlestr= ['Input frequency - best ' num2str(100*top_frac) '% of whole population.'];
end

if graph
    isymreg_plot_input_frequency(hitvec,titlestr, ...
        'ISYMREG population input frequency',false);
end

if nargout > 0
    hvec = hitvec';
end
