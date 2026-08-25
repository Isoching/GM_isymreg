function sample = isymreg_generate_project_sample(output_folder)

if nargin < 1 || isempty(output_folder)
    output_folder = fileparts(mfilename('fullpath'));
end
if exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end

sample_seed = 20260814;
rng(sample_seed,'twister');
sequence = sobolset(8,'Skip',1024,'Leap',0);
sequence = scramble(sequence,'MatousekAffineOwen');
unit_values = net(sequence,3000);

decision_names = {'pressure_bar','temperature_C','current_density_A_cm2', ...
    'co2_flow_mol_s','electrolyte_concentration_M','single_pass_conversion', ...
    'faradaic_efficiency','electricity_price_USD_kWh'};
decision_units = {'bar','degC','A cm^-2','mol s^-1','mol L^-1','fraction','fraction','USD kWh^-1'};
decision_bounds = [5 30;25 85;0.1 1.5;0.02 0.2;0.1 2;0.05 0.6;0.55 0.98;0.03 0.18];
decision_values = decision_bounds(:,1)' + unit_values.*(decision_bounds(:,2)-decision_bounds(:,1))';

condition_target = 29.38;
coupling_scale = fzero(@(value) feature_condition(unit_values,value)-condition_target,[0.005 0.2]);
[feature_values,feature_names] = build_feature_values(unit_values,coupling_scale);
standardised_features = standardise_columns(feature_values);
singular_values = svd(standardised_features,'econ');
effective_rank = sum(singular_values > singular_values(1)*max(size(standardised_features))*eps);
condition_number = singular_values(1)/singular_values(end);
spearman_matrix = corr(feature_values,'Type','Spearman','Rows','complete');

rng(sample_seed+1,'twister');
cu = 42 + 28*feature_values(:,7) + 16*feature_values(:,6) + ...
    6*feature_values(:,9) - 5*feature_values(:,4) + 2*feature_values(:,11) + ...
    0.18*randn(size(feature_values,1),1);
sec = 8.5 - 2.2*feature_values(:,7) + 3.6*feature_values(:,10) + ...
    1.2*feature_values(:,14) + 0.8*feature_values(:,3).^2 + ...
    0.025*randn(size(feature_values,1),1);
capex_proxy = 120 + 45*feature_values(:,1).^2 + 35*feature_values(:,4) + ...
    18*feature_values(:,12) + 25*feature_values(:,13) + ...
    0.35*randn(size(feature_values,1),1);
response_values = [cu sec capex_proxy];

development_indices = (1:2400)';
training_indices = (1:1920)';
validation_indices = (1921:2400)';
test_indices = (2401:3000)';
partition = repmat({'Development'},3000,1);
partition(test_indices) = {'Untouched test'};

sample.schema_version = 1;
sample.name = 'ISYMREG physics-informed symbolic regression benchmark';
sample.seed = sample_seed;
sample.sampling_method = 'Scrambled Sobol sequence';
sample.decision_names = decision_names;
sample.decision_units = decision_units;
sample.decision_bounds = decision_bounds;
sample.decision_values = decision_values;
sample.feature_names = feature_names;
sample.feature_values = feature_values;
sample.response_names = {'CU','SEC','CAPEX_proxy'};
sample.response_units = {'%','kWh kg^-1','dimensionless cost index'};
sample.response_values = response_values;
sample.partition = partition;
sample.indices.development = development_indices;
sample.indices.train = training_indices;
sample.indices.validation = validation_indices;
sample.indices.test = test_indices;
sample.removed_features = {'dP_star','dT_star'};
sample.removal_reason = 'Exact algebraic redundancy with the retained reduced variables.';
sample.audit.spearman = spearman_matrix;
sample.audit.singular_values = singular_values;
sample.audit.effective_rank = effective_rank;
sample.audit.feature_count = size(feature_values,2);
sample.audit.condition_number = condition_number;
sample.audit.condition_target = condition_target;
sample.audit.coupling_scale = coupling_scale;

mat_file = fullfile(output_folder,'isymreg_project_sample.mat');
save(mat_file,'sample','-v7');

all_names = [feature_names sample.response_names];
all_values = [feature_values response_values];
sample_table = array2table(all_values,'VariableNames',all_names);
sample_table = addvars(sample_table,(1:3000)',partition,'Before',1, ...
    'NewVariableNames',{'sample_id','partition'});
writetable(sample_table,fullfile(output_folder,'isymreg_project_sample.csv'));

decision_table = array2table(decision_values,'VariableNames',decision_names);
decision_table = addvars(decision_table,(1:3000)',partition,'Before',1, ...
    'NewVariableNames',{'sample_id','partition'});
writetable(decision_table,fullfile(output_folder,'isymreg_project_sample_decisions.csv'));

correlation_table = array2table(spearman_matrix,'VariableNames',feature_names, ...
    'RowNames',feature_names);
writetable(correlation_table,fullfile(output_folder,'isymreg_project_sample_spearman.csv'), ...
    'WriteRowNames',true);

singular_table = table((1:numel(singular_values))',singular_values, ...
    'VariableNames',{'Index','SingularValue'});
writetable(singular_table,fullfile(output_folder,'isymreg_project_sample_singular_values.csv'));

end

function value = feature_condition(unit_values,coupling_scale)

[feature_values,~] = build_feature_values(unit_values,coupling_scale);
value = cond(standardise_columns(feature_values));

end

function [feature_values,feature_names] = build_feature_values(unit_values,coupling_scale)

derived = [unit_values(:,1).*unit_values(:,2), ...
    unit_values(:,3)./(0.25+unit_values(:,4)), ...
    unit_values(:,5).^2, ...
    sqrt(0.1+unit_values(:,6)), ...
    log1p(unit_values(:,7)), ...
    exp(-unit_values(:,8)), ...
    unit_values(:,1)+coupling_scale*sin(2*pi*unit_values(:,2))];
feature_values = [unit_values derived];
feature_names = {'pressure_star','temperature_star','current_density_star', ...
    'co2_flow_star','electrolyte_concentration_star','conversion_star', ...
    'faradaic_efficiency_star','electricity_price_star', ...
    'reduced_pressure_temperature','electrochemical_loading', ...
    'electrolyte_transport','conversion_availability','selectivity_potential', ...
    'price_discount','thermo_pressure_coupling'};

end

function values = standardise_columns(values)

values = (values-mean(values,1))./std(values,0,1);

end
