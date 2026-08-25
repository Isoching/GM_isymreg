function isr = isymreg_electrolysis_sample_config(isr,sample_id,profile)
%ISYMREG_ELECTROLYSIS_SAMPLE_CONFIG Configure one packaged GM1.0 sample.

if nargin < 2 || isempty(sample_id)
    sample_id = 'eH2O_PTJ_HTO';
end
if nargin < 3 || isempty(profile)
    profile = 'production';
end

entry = isymreg_electrolysis_sample_catalog(sample_id);
sample_root = fileparts(mfilename('fullpath'));
data_file = fullfile(sample_root,'data',entry.data_file);
raw_data = readmatrix(data_file);
raw_data = raw_data(all(isfinite(raw_data),2),:);
if ~isequal(size(raw_data),[entry.row_count 4])
    error('ISYMREG:InvalidElectrolysisSample', ...
        'Sample %s must contain %d rows and four numeric columns.', ...
        entry.id,entry.row_count);
end

split = isymreg_split_data(raw_data,entry.split_ratios,entry.split_seed);
scaler = isymreg_fit_scaler(split.train);
train_data = isymreg_apply_scaler(split.train,scaler);
validation_data = isymreg_apply_scaler(split.validation,scaler);
test_data = isymreg_apply_scaler(split.test,scaler);

isr.userdata.xtrain = train_data(:,1:end-1);
isr.userdata.ytrain = train_data(:,end);
isr.userdata.xval = validation_data(:,1:end-1);
isr.userdata.yval = validation_data(:,end);
isr.userdata.xtest = test_data(:,1:end-1);
isr.userdata.ytest = test_data(:,end);
isr.userdata.raw_data = raw_data;
isr.userdata.scaler = scaler;
isr.userdata.split = rmfield(split,{'train','validation','test'});
isr.userdata.name = entry.id;
isr.userdata.sample_id = entry.id;
isr.userdata.sample_profile = lower(char(profile));
isr.userdata.data_file = data_file;
isr.userdata.input_units = entry.input_units;
isr.userdata.output_unit = entry.output_unit;
isr.userdata.showgraphs = false;
isr.userdata.stats = false;

isr.runcontrol.pop_size = entry.pop_size;
isr.runcontrol.timeout = entry.timeout;
isr.runcontrol.runs = entry.runs;
isr.selection.tournament.size = entry.tournament_size;
isr.selection.tournament.p_pareto = 0.7;
isr.selection.elite_fraction = 0.3;
isr.selection.environmental.enable = true;
isr.nodes.const.p_int = entry.integer_probability;
isr.fitness.terminate = true;
isr.fitness.terminate_value = entry.terminate_value;
isr.fitness.regression.lambda = 1e-8;
isr.fitness.constraints.penalty_weight = 0;
isr.fitness.physical.enable = true;
isr.fitness.physical.strict = false;
isr.treedef.max_depth = entry.max_depth;
isr.treedef.max_mutate_depth = entry.max_depth;
isr.genes.max_genes = entry.max_genes;
isr.evolution.refinement.enable = true;
isr.evolution.refinement.interval = 2;
isr.evolution.refinement.fraction = 0.08;
isr.evolution.refinement.maximum_candidates = 4;
isr.evolution.refinement.maximum_relative_loss = 1e-6;
isr.evolution.complexity_control.enable = true;
isr.evolution.complexity_control.target_quantile = 0.75;
isr.evolution.complexity_control.stagnation_window = 8;
isr.evolution.islands.enable = true;
isr.evolution.islands.count = 2;
isr.evolution.islands.migration.interval = 5;
isr.evolution.islands.migration.migrant_count = 1;
isr.evolution.annealing.enable = true;
isr.evolution.annealing.interval = 4;
isr.evolution.annealing.fraction = 0.05;
isr.evolution.annealing.maximum_candidates = 2;
isr.evolution.operator_adaptation.enable = true;

response_column = scaler.columns;
isr.fitness.constraints.output_bounds = ...
    (entry.output_bounds-scaler.offset(response_column)) ./ ...
    scaler.scale(response_column);
isr.nodes.inputs.names = entry.input_names;
isr.nodes.output.name = entry.output_name;
isr.nodes.functions.name = {'times','minus','plus','psqroot','pdiv', ...
    'square','pexp','plog','cube','neg','negexp','add3','mult3'};

switch lower(char(profile))
    case 'production'
        % The settings above reproduce the six archived GM1.0 cases.
    case 'quick'
        isr.runcontrol.pop_size = 80;
        isr.runcontrol.num_gen = 12;
        isr.runcontrol.runs = 1;
        isr.runcontrol.timeout = Inf;
        isr.runcontrol.quiet = true;
        isr.runcontrol.verbose = 0;
        isr.runcontrol.parallel.enable = false;
        isr.runcontrol.parallel.auto = false;
    case 'smoke'
        isr.runcontrol.pop_size = 24;
        isr.runcontrol.num_gen = 2;
        isr.runcontrol.runs = 1;
        isr.runcontrol.timeout = Inf;
        isr.runcontrol.quiet = true;
        isr.runcontrol.verbose = 0;
        isr.runcontrol.parallel.enable = false;
        isr.runcontrol.parallel.auto = false;
        isr.fitness.terminate = false;
        isr.evolution.refinement.enable = false;
        isr.evolution.islands.enable = false;
        isr.evolution.annealing.enable = false;
        isr.evolution.operator_adaptation.enable = false;
    otherwise
        error('ISYMREG:UnknownSampleProfile', ...
            'Unknown electrolysis sample profile: %s',char(profile));
end

end
