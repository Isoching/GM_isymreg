function isr = isymreg_project_sample_config(isr,response_name,profile)

if nargin < 2 || isempty(response_name)
    response_name = 'CU';
end
if nargin < 3 || isempty(profile)
    profile = 'fair_budget';
end
sample = isymreg_load_project_sample();
response_index = find(strcmpi(sample.response_names,response_name),1);
if isempty(response_index)
    error('ISYMREG:UnknownSampleResponse','Unknown project-sample response: %s',response_name);
end

raw_data = [sample.feature_values sample.response_values(:,response_index)];
train_indices = sample.indices.train;
validation_indices = sample.indices.validation;
test_indices = sample.indices.test;
scaler = isymreg_fit_scaler(raw_data(train_indices,:));
scaled_data = isymreg_apply_scaler(raw_data,scaler);

isr.userdata.xtrain = scaled_data(train_indices,1:end-1);
isr.userdata.ytrain = scaled_data(train_indices,end);
isr.userdata.xval = scaled_data(validation_indices,1:end-1);
isr.userdata.yval = scaled_data(validation_indices,end);
isr.userdata.xtest = scaled_data(test_indices,1:end-1);
isr.userdata.ytest = scaled_data(test_indices,end);
isr.userdata.raw_data = raw_data;
isr.userdata.scaler = scaler;
isr.userdata.split.seed = sample.seed;
isr.userdata.split.ratios = [0.64 0.16 0.20];
isr.userdata.split.indices.train = train_indices;
isr.userdata.split.indices.validation = validation_indices;
isr.userdata.split.indices.test = test_indices;
isr.userdata.name = ['ISYMREG_PROJECT_SAMPLE_' upper(sample.response_names{response_index})];
isr.userdata.showgraphs = false;
isr.userdata.stats = false;

isr.nodes.inputs.names = sample.feature_names;
isr.nodes.output.name = sample.response_names{response_index};
isr.nodes.functions.name = {'times','minus','plus','psqroot','pdiv','square','pexp','plog','neg'};
isr.nodes.const.p_ERC = 0.12;
isr.nodes.const.p_int = 0.25;
isr.nodes.const.range = [-5 5];
isr.treedef.max_depth = 4;
isr.treedef.max_mutate_depth = 4;
isr.genes.max_genes = 5;
isr.selection.tournament.size = 12;
isr.selection.tournament.p_pareto = 0.7;
isr.selection.elite_fraction = 0.2;
isr.selection.environmental.enable = true;
isr.runcontrol.runs = 1;
isr.runcontrol.timeout = Inf;
isr.runcontrol.verbose = 0;
isr.runcontrol.quiet = true;
isr.runcontrol.parallel.enable = false;
isr.runcontrol.parallel.auto = false;
isr.fitness.terminate = false;
isr.fitness.regression.lambda = 1e-8;
isr.fitness.constraints.penalty_weight = 0;
isr.fitness.constraints.output_bounds = response_bounds(sample.response_names{response_index},scaler);
isr.evolution.refinement.enable = true;
isr.evolution.refinement.interval = 3;
isr.evolution.refinement.fraction = 0.05;
isr.evolution.refinement.maximum_candidates = 3;
isr.evolution.complexity_control.enable = true;
isr.evolution.complexity_control.target_quantile = 0.75;
isr.evolution.operator_adaptation.enable = true;

switch lower(profile)
    case 'test'
        isr.runcontrol.pop_size = 20;
        isr.runcontrol.num_gen = 2;
        isr.evolution.refinement.enable = false;
        isr.evolution.operator_adaptation.enable = false;
    case 'quick'
        isr.runcontrol.pop_size = 50;
        isr.runcontrol.num_gen = 8;
    case 'benchmark'
        isr.runcontrol.pop_size = 100;
        isr.runcontrol.num_gen = 30;
        isr.evolution.diversity_recovery.enable = true;
    case 'fair_budget'
        isr.runcontrol.pop_size = 100;
        isr.runcontrol.num_gen = 30;
        isr.nodes.functions.name = {'times','minus','plus','square'};
        isr.evolution.refinement.enable = false;
        isr.evolution.annealing.enable = false;
        isr.evolution.diversity_recovery.enable = true;
        isr.runcontrol.parallel.enable = false;
        isr.runcontrol.parallel.auto = false;
    case 'wall_clock'
        isr.runcontrol.pop_size = 100;
        isr.runcontrol.num_gen = 1000000;
        isr.runcontrol.timeout = 60;
        isr.nodes.functions.name = {'times','minus','plus','square'};
        isr.evolution.refinement.enable = false;
        isr.evolution.annealing.enable = false;
        isr.evolution.diversity_recovery.enable = true;
        isr.runcontrol.parallel.enable = false;
        isr.runcontrol.parallel.auto = false;
    otherwise
        error('ISYMREG:UnknownSampleProfile','Unknown project-sample profile: %s',profile);
end

end

function bounds = response_bounds(response_name,scaler)

switch upper(response_name)
    case 'CU'
        raw_bounds = [0 100];
    otherwise
        raw_bounds = [0 Inf];
end
response_column = scaler.columns;
bounds = (raw_bounds-scaler.offset(response_column))./scaler.scale(response_column);

end
