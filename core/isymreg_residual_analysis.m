function varargout = isymreg_residual_analysis(isr,selector,options)

varargout = {};

if nargin < 2
    error('VALIDATE:NotEnoughInputArguments','Not enough input arguments');
end

max_lag = 50;
confidence = 0.95;
knockout = 0;
partition_request = '';

if nargin == 3
    if ~isstruct(options)
        error('RESIDS:OptionsNotAStructure','The options argument must be a structure.');
    end
    if isymreg_struct_field(options,'Knockout')
        knockout = options.Knockout;
    end
    if isymreg_struct_field(options,'Conf')
        confidence = options.Conf;
    end
    if isymreg_struct_field(options,'MaxTau')
        max_lag = options.MaxTau;
    end
    [has_partition,partition_value] = isymreg_struct_field(options,'Partition');
    if has_partition
        partition_request = partition_value;
    end
end

[evaluation_strings,isr,partition_index,available] = ...
    resolve_residual_target(isr,selector,partition_request);
if ~available
    return;
end

isr.userdata.showgraphs = false;

if ~isempty(knockout) && any(knockout)
    if partition_index == 3
        error('ISYMREG:TestResidualKnockoutUnsupported', ...
            'Test residuals are immutable and cannot be recomputed after gene knockout.');
    end
    evaluation_strings = isymreg_knockout_genes(evaluation_strings,knockout);
    isr.state.force_compute_theta = true;
end

if partition_index == 3
    audit = isymreg_get_test_audit(isr,selector);
    if ~audit.available || ~isfield(audit,'response') || isempty(audit.response)
        error('ISYMREG:UnavailableResidualData','%s',audit.message);
    end
    if ~isfield(audit,'prediction') || isempty(audit.prediction) || ...
            ~isequal(size(audit.prediction),size(audit.response)) || ...
            any(~isfinite(audit.prediction(:))) || ...
            any(~isfinite(audit.response(:))) || ...
            ~isreal(audit.prediction) || ~isreal(audit.response)
        error('ISYMREG:UnavailableResidualData', ...
            'The stored test audit does not contain a complete finite prediction pair.');
    end
    prediction = audit.prediction;
    response = audit.response;
    partition_title = 'Test';
else
    partition_keys = {'train','validation','test'};
    partitions = isymreg_dataset_partitions(isr,partition_keys{partition_index});
    partition = partitions(partition_index);
    if ~partition.available
        error('ISYMREG:UnavailableResidualData','%s',partition.message);
    end
    prediction = evaluate_partition_prediction(isr,evaluation_strings,partition_index);
    response = partition.response;
    partition_title = partition.title;
end
if size(response,2) ~= 1
    error('ISYMREG:MultiOutputResidualUnsupported', ...
        'Residual autocorrelation analysis currently supports one output at a time.');
end
residual_label = [lower(partition_title) ' data'];

if numel(response) <= max_lag
    max_lag = numel(response)-1;
end

residual = response-prediction;
confidence_bound = isymreg_quantile(confidence_probability(confidence))/sqrt(numel(residual));
residual_norm = sum(residual.^2);
mean_squared_error = residual_norm/numel(residual);
residual_mean = mean(residual);
[maximum_error,maximum_index] = max(abs(residual));
residual_autocorrelation = zeros(1,max_lag+1);

for lag = 0:max_lag
    residual_autocorrelation(lag+1) = residual_correlation(residual,lag);
end

residual_autocorrelation = residual_autocorrelation/residual_autocorrelation(1);

if nargout == 0
    figure_handle = figure();
    sample_index = 1:numel(residual);

    subplot(2,1,1);
    plot(sample_index,residual,'Color','r','Linewidth',2);
    hold on;
    plot([sample_index(1) sample_index(end)],[residual_mean residual_mean],'--b','LineWidth',2);
    stem(sample_index(maximum_index),residual(maximum_index),'k','LineWidth',2);
    xlabel('Sample');
    ylabel('Output error');
    title(['Mean squared error: ' num2str(mean_squared_error) ...
        '; Max abs error: ' num2str(maximum_error)]);
    grid;

    subplot(2,1,2);
    stem(1:max_lag,residual_autocorrelation(2:end),'Color','b','Linewidth',2);
    hold on;
    plot([1 max_lag],[confidence_bound confidence_bound],':r','Linewidth',2);
    plot([1 max_lag],-[confidence_bound confidence_bound],':r','Linewidth',2);
    xlabel('Lags [Samples]');
    xlim([1 max_lag]);
    title(['Autocorrelation of residuals (with P=' num2str(confidence) ' confidence)']);
    set(figure_handle,'NumberTitle','off');
    set(figure_handle,'Name',['Resid. analysis: ' residual_label]);
end

if nargout > 0
    varargout{1} = residual;
end

if nargout > 1
    statistics = struct;
    statistics.MaxError = maximum_error;
    statistics.Mean = residual_mean;
    statistics.ResidNorm = residual_norm;
    statistics.MSE = mean_squared_error;
    statistics.RErr = residual_autocorrelation(2:end);
    statistics.ConfBnd = confidence_bound;
    varargout{2} = statistics;
end

function [evaluation_strings,isr,partition_index,available] = ...
        resolve_residual_target(isr,selector,partition_request)

available = true;
partition_index = 1;
selector_text = selector;
if isstring(selector_text) && isscalar(selector_text)
    selector_text = char(selector_text);
end

if ischar(selector_text)
    selector_name = lower(strtrim(selector_text));
    if strcmp(selector_name,'valbest')
        partition_index = 2;
    elseif strcmp(selector_name,'testbest')
        partition_index = 3;
    end
    if ismember(selector_name,{'valbest','testbest'}) && ...
            ~isfield(isr.results,selector_name)
        disp(['No ' partition_name(partition_index) ...
            ' results/data were found. Try isymreg_evaluate_model(isr,''best'') instead.']);
        evaluation_strings = {};
        available = false;
        return;
    end
end

if ~isempty(partition_request)
    partition_index = residual_partition_index(partition_request);
end

if isstruct(selector) && (~isfield(selector,'source') || ...
        ~(strcmpi(selector.source,'isymreg_model_to_struct') || ...
        strcmpi(selector.source,'isymreg_genes_to_model')))
    error('Invalid argument.');
end

model = isymreg_resolve_model(isr,selector);
evaluation_strings = model.evaluation_strings;

if ~isempty(model.population_index)
    isr.state.current_individual = model.population_index;
else
    isr.fitness.returnvalues{isr.state.current_individual} = model.coefficients;
end

function name = partition_name(partition_index)

names = {'training','validation','test'};
name = names{partition_index};

function partition_index = residual_partition_index(value)

if isstring(value) && isscalar(value)
    value = char(value);
end
if ~ischar(value) || size(value,1) ~= 1
    error('ISYMREG:InvalidResidualPartition', ...
        'Residual partition must be train, validation, or test.');
end
value = lower(strtrim(value));
if ismember(value,{'train','training'})
    partition_index = 1;
elseif ismember(value,{'val','validation'})
    partition_index = 2;
elseif strcmp(value,'test')
    partition_index = 3;
else
    error('ISYMREG:InvalidResidualPartition', ...
        'Residual partition must be train, validation, or test.');
end

function prediction = evaluate_partition_prediction(isr,evaluation_strings,partition_index)

if partition_index == 1
    [~,~,~,prediction] = feval(isr.fitness.fitfun,evaluation_strings,isr);
elseif partition_index == 2
    [~,~,~,~,~,~,~,~,~,~,~,~,~,prediction] = ...
        feval(isr.fitness.fitfun,evaluation_strings,isr);
else
    [~,~,~,~,~,prediction] = feval(isr.fitness.fitfun,evaluation_strings,isr);
end

function value = residual_correlation(residual,lag)

value = sum(residual(1:end-lag).*residual(1+lag:end))/(numel(residual)-lag);

function probability = confidence_probability(confidence)

probability = 1-0.5*(1-confidence);

function value = isymreg_quantile(probability)

value = sqrt(2)*erfinv(2*probability-1);

function [field_exists,field_value] = isymreg_struct_field(structure,structure_fields)

field_exists = true;
fields_to_check = strsplit(structure_fields,'.');
field_index = 1;
substructure = structure;

while field_exists && field_index <= numel(fields_to_check)
    field_name = fields_to_check{field_index};
    if ~isstruct(substructure) || ~isfield(substructure,field_name)
        field_exists = false;
    else
        substructure = substructure.(field_name);
    end
    field_index = field_index+1;
end

if field_exists
    field_value = substructure;
else
    field_value = [];
end
