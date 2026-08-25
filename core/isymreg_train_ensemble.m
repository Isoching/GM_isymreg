function ensemble = isymreg_train_ensemble(config_function,seeds,options)

if nargin < 2 || isempty(seeds)
    seeds = 42:46;
end

if nargin < 3 || isempty(options)
    options = struct;
end

validateattributes(seeds,{'numeric'},{'vector','integer','nonnegative','nonempty'});
options = complete_options(options);
member_count = numel(seeds);
members = cell(member_count,1);
selectors = cell(member_count,1);
train_rmse = zeros(member_count,1);
validation_rmse = NaN(member_count,1);
test_rmse = NaN(member_count,1);

for member_index = 1:member_count
    run_config = @(isr) ensemble_config(isr,config_function,options);
    members{member_index} = isymreg_run(run_config,seeds(member_index));
    if isfield(members{member_index}.results,'selected')
        selectors{member_index} = 'selected';
    elseif isfield(members{member_index}.results,'valbest')
        selectors{member_index} = 'valbest';
    else
        selectors{member_index} = 'best';
    end
    model = isymreg_model_to_struct(members{member_index},selectors{member_index},false,false,true);
    train_rmse(member_index) = model.train.rmse;
    if ~model.val.warning
        validation_rmse(member_index) = model.val.rmse;
    end
    if ~model.test.warning
        test_rmse(member_index) = model.test.rmse;
    end
end

ensemble.config_function = config_function;
ensemble.seeds = seeds(:);
ensemble.members = members;
ensemble.selectors = selectors;
ensemble.metrics = table(seeds(:),train_rmse,validation_rmse,test_rmse, ...
    'VariableNames',{'Seed','TrainRMSE','ValidationRMSE','TestRMSE'});
ensemble.source = 'isymreg_train_ensemble';

function isr = ensemble_config(isr,config_function,options)

isr = feval(config_function,isr);
isr = apply_options(isr,options);

function options = complete_options(options)

defaults.pop_size = [];
defaults.num_gen = [];
defaults.runs = 1;
defaults.timeout = Inf;
defaults.quiet = true;
defaults.parallel = false;
names = fieldnames(defaults);
for index = 1:numel(names)
    if ~isfield(options,names{index})
        options.(names{index}) = defaults.(names{index});
    end
end

function isr = apply_options(isr,options)

if ~isempty(options.pop_size)
    isr.runcontrol.pop_size = options.pop_size;
end
if ~isempty(options.num_gen)
    isr.runcontrol.num_gen = options.num_gen;
end
isr.runcontrol.runs = options.runs;
isr.runcontrol.timeout = options.timeout;
isr.runcontrol.quiet = options.quiet;
isr.runcontrol.verbose = 0;
isr.runcontrol.parallel.enable = logical(options.parallel);
isr.runcontrol.parallel.auto = false;
isr.userdata.showgraphs = false;
isr.userdata.stats = false;
isr.fitness.terminate = false;
