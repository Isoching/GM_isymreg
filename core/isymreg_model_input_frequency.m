function hvec=isymreg_model_input_frequency(isr,ID)

hitvec = [];

if nargin < 2
    disp('Usage: frequencies = isymreg_model_input_frequency(isr,selector)');
    return;
end

if nargout < 1
    graph = true;
else
    graph = false;
end

if isfield(isr.userdata,'name') && ~isempty(isr.userdata.name)
    setname = ['Data: ' isr.userdata.name];
else
    setname = '';
end

if isnumeric(ID)

    if ID < 1 || ID > numel(isr.pop)
        disp('Invalid value of supplied numerical identifier ID.');
        return;
    end

    model = isr.pop{ID};
    title_str = ['Input frequency in individual with ID: ' int2str(ID)];

elseif ischar(ID) && strcmpi(ID,'best')

    model = isr.results.best.individual;
    title_str = 'Input frequency in best individual.';

elseif ischar(ID) && strcmpi(ID,'selected')

    if ~isfield(isr.results,'selected')
        error('No selected model is available. Use the best selector instead.');
    end

    model = isr.results.selected.individual;
    title_str = 'Input frequency in the selected individual.';

elseif ischar(ID) && strcmpi(ID,'valbest')

    if ~isfield(isr.results,'valbest')
        error('No validation model is available. Use the best selector instead.');
    end

    model = isr.results.valbest.individual;
    title_str = 'Input frequency in best validation individual.';

elseif ischar(ID) && strcmpi(ID,'testbest')

    if ~isfield(isr.results,'testbest')
        error('No test model is available. Use the best selector instead.');
    end

    model = isr.results.testbest.individual;
    title_str = 'Input frequency in best test individual.';

elseif iscell(ID)
    model = ID;
    title_str = ('Input frequency in user model.');

elseif isstruct(ID) && isfield(ID,'genes')
     model = ID.genes.geneStrs;
     title_str = ('Input frequency in user model.');

else
    error('Illegal argument');
end

numx = isr.nodes.inputs.num_inp;
hitvec = isymreg_scan_gene_inputs(model,numx);

if graph
    isymreg_plot_input_frequency(hitvec,{setname,title_str}, ...
        'ISYMREG model input frequency',true);
end

hitvec = hitvec';

if nargout > 0
    hvec = hitvec;
end
