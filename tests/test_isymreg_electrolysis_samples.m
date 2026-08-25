function tests = test_isymreg_electrolysis_samples

tests = functiontests(localfunctions);

function setupOnce(test_case)

test_case.TestData.original_path = path;
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

function teardownOnce(test_case)

path(test_case.TestData.original_path);

function test_six_sample_catalog_contract(test_case)

expected_ids = { ...
    'eCO2_VTU_FE', ...
    'eCO2_VTU_J', ...
    'eCO2_VTU_SPCE', ...
    'eH2O_PTJ_FE', ...
    'eH2O_PTJ_HTO', ...
    'eH2O_PTJ_V'};
catalog = isymreg_electrolysis_sample_catalog();

verifyEqual(test_case,numel(catalog),6);
verifyEqual(test_case,{catalog.id},expected_ids);
for sample_index = 1:numel(expected_ids)
    selected = isymreg_electrolysis_sample_catalog(expected_ids{sample_index});
    verifyEqual(test_case,selected.id,expected_ids{sample_index});
end

function test_six_sample_configurations_and_locked_partitions(test_case)

sample_ids = { ...
    'eCO2_VTU_FE', ...
    'eCO2_VTU_J', ...
    'eCO2_VTU_SPCE', ...
    'eH2O_PTJ_FE', ...
    'eH2O_PTJ_HTO', ...
    'eH2O_PTJ_V'};
expected_rows = [41 41 41 16 54 32];
expected_counts = [ ...
    29 6 6; ...
    29 6 6; ...
    29 6 6; ...
    11 3 2; ...
    38 8 8; ...
    22 5 5];

for sample_index = 1:numel(sample_ids)
    wrapper = str2func(sample_ids{sample_index});
    isr = wrapper(isymreg_defaults(),'smoke');
    raw_data = isr.userdata.raw_data;
    indices = isr.userdata.split.indices;
    scaler = isr.userdata.scaler;
    counts = [numel(indices.train) numel(indices.validation) numel(indices.test)];

    verifyEqual(test_case,isr.userdata.sample_id,sample_ids{sample_index});
    verifySize(test_case,raw_data,[expected_rows(sample_index) 4]);
    verifyEqual(test_case,counts,expected_counts(sample_index,:));
    verifySize(test_case,isr.userdata.xtrain,[counts(1) 3]);
    verifySize(test_case,isr.userdata.xval,[counts(2) 3]);
    verifySize(test_case,isr.userdata.xtest,[counts(3) 3]);
    verifySize(test_case,isr.userdata.ytrain,[counts(1) 1]);
    verifySize(test_case,isr.userdata.yval,[counts(2) 1]);
    verifySize(test_case,isr.userdata.ytest,[counts(3) 1]);
    verifyEqual(test_case,numel(isr.nodes.inputs.names),3);

    verifyEmpty(test_case,intersect(indices.train,indices.validation));
    verifyEmpty(test_case,intersect(indices.train,indices.test));
    verifyEmpty(test_case,intersect(indices.validation,indices.test));
    all_indices = [indices.train(:); indices.validation(:); indices.test(:)];
    verifyEqual(test_case,sort(all_indices),(1:expected_rows(sample_index))');

    raw_train = raw_data(indices.train,:);
    verifyEqual(test_case,scaler.offset,zeros(1,4),'AbsTol',0);
    verifyEqual(test_case,scaler.scale,max(abs(raw_train),[],1),'AbsTol',0);
    scaled_data = isymreg_apply_scaler(raw_data,scaler);
    verifyEqual(test_case,isr.userdata.xtrain, ...
        scaled_data(indices.train,1:3),'AbsTol',0);
    verifyEqual(test_case,isr.userdata.ytrain, ...
        scaled_data(indices.train,4),'AbsTol',0);
    verifyEqual(test_case,isr.userdata.xval, ...
        scaled_data(indices.validation,1:3),'AbsTol',0);
    verifyEqual(test_case,isr.userdata.yval, ...
        scaled_data(indices.validation,4),'AbsTol',0);
    verifyEqual(test_case,isr.userdata.xtest, ...
        scaled_data(indices.test,1:3),'AbsTol',0);
    verifyEqual(test_case,isr.userdata.ytest, ...
        scaled_data(indices.test,4),'AbsTol',0);
end

function test_scaler_is_independent_of_validation_and_test_values(test_case)

isr = isymreg_electrolysis_sample_config( ...
    isymreg_defaults(),'eH2O_PTJ_HTO','smoke');
indices = isr.userdata.split.indices;
raw_data = isr.userdata.raw_data;
training_scale = max(abs(raw_data(indices.train,:)),[],1);
nontraining_scale = max(abs(raw_data([indices.validation indices.test],:)),[],1);

verifyEqual(test_case,isr.userdata.scaler.scale,training_scale,'AbsTol',0);
verifyEqual(test_case,isr.userdata.scaler.method,'training-max-absolute');
verifyTrue(test_case,all(isfinite(nontraining_scale)));

function test_electrolysis_sample_smoke_run(test_case)

random_state = rng;
restore_random_state = onCleanup(@() rng(random_state));
isr = isymreg_run(@isymreg_smoke_electrolysis_config,42);
model = isymreg_model_to_struct(isr,'selected',false,false,true);

verifyTrue(test_case,isr.state.run_completed);
verifyEqual(test_case,isr.userdata.sample_id,'eH2O_PTJ_HTO');
verifyEqual(test_case,func2str(isr.fitness.fitfun),'isymreg_regression_fitness');
verifyTrue(test_case,model.valid);
verifyTrue(test_case,isfinite(model.train.rmse));
verifyTrue(test_case,isfinite(model.val.rmse));
verifyTrue(test_case,isfinite(model.test.rmse));
clear restore_random_state
