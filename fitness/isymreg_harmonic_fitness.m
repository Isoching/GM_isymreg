function [fitness,isr] = isymreg_harmonic_fitness(evaluation_strings,isr)

try
    evaluation_isr = ensure_harmonic_registry(isr);
    [~,gene_outputs] = isymreg_evaluate_genes( ...
        evaluation_isr,evaluation_strings,isr.userdata.x, ...
        struct('expression_format','decoded'));
    if size(gene_outputs,2) ~= 1
        error('ISYMREG:InvalidHarmonicModel', ...
            'The harmonic fitness function expects exactly one gene.');
    end
    response = isr.userdata.y(:);
    residuals = response-gene_outputs(:,1);
    fitness = sqrt(mean(residuals.^2));
catch
    fitness = Inf;
end

isr.fitness.returnvalues{isr.state.current_individual} = [];

function isr = ensure_harmonic_registry(isr)

if isfield(isr,'nodes') && isfield(isr.nodes,'functions') && ...
        isfield(isr.nodes.functions,'name') && ~isempty(isr.nodes.functions.name)
    return
end
names = {'plus','sin','times','cos'};
isr.nodes.functions.name = names;
isr.nodes.functions.arity = [2 1 2 1];
isr.nodes.functions.active = true(1,numel(names));
isr.nodes.functions.num_active = numel(names);
isr.nodes.functions.afid = 'abcd';
isr.nodes.functions.active_name_UC = cellfun(@upper,names,'UniformOutput',false);
isr.nodes.functions.pure = true(1,numel(names));
isr.nodes.adf.use = false;
isr.nodes.adf.name = {};
isr.nodes.adf.expr = {};
