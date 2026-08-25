function tests = test_isymreg_config_validation

tests = functiontests(localfunctions);

end

function setupOnce(test_case)

test_case.TestData.original_path = path;
test_case.TestData.log_warning = warning('query','MATLAB:log:logOfZero');
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

end

function teardownOnce(test_case)

path(test_case.TestData.original_path);
warning(test_case.TestData.log_warning.state,'MATLAB:log:logOfZero');

end

function test_response_row_vectors_are_persisted(test_case)

isr = isymreg_defaults;
isr.userdata.xtrain = [(1:4)' (5:8)'];
isr.userdata.ytrain = [2 4 6 8];
isr.userdata.xval = [2 6;3 7];
isr.userdata.yval = [4 6];
isr.userdata.xtest = [4 8;5 9];
isr.userdata.ytest = [8 10];
validated = isymreg_validate_config(isr);

verifySize(test_case,validated.userdata.ytrain,[4 1]);
verifySize(test_case,validated.userdata.yval,[2 1]);
verifySize(test_case,validated.userdata.ytest,[2 1]);
verifyEqual(test_case,validated.userdata.yval,[4;6]);
verifyEqual(test_case,validated.userdata.ytest,[8;10]);

end

function test_active_learning_configuration_is_normalized(test_case)

isr = multioutput_configuration;
isr.active_learning.enable = true;
isr.active_learning.candidate_inputs = [-2 1;0 0;2 -1];
isr.active_learning.input_scale = ' RAW ';
isr.active_learning.training_inputs = [-1 0;1 0];
isr.active_learning.training_input_scale = 'raw';
isr.active_learning.output_weights = [3 1];
isr.active_learning.output_scale = 2;
isr.active_learning.output_names = {'force','energy'};
isr.active_learning.feasibility_tolerance = 1e-4;
validated = isymreg_validate_config(isr);

verifyEqual(test_case,validated.active_learning.input_scale,'raw');
verifyEqual(test_case,validated.active_learning.training_input_scale,'raw');
verifyEqual(test_case,validated.active_learning.output_weights,[0.75 0.25], ...
    'AbsTol',1e-14);
verifyEqual(test_case,validated.active_learning.output_scale,[2 2]);
verifyEqual(test_case,validated.active_learning.output_names,{'force','energy'});

end

function test_invalid_active_learning_shapes_are_rejected(test_case)

isr = multioutput_configuration;
isr.active_learning.enable = true;
isr.active_learning.candidate_inputs = ones(3,1);
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.training_inputs = ones(3,1);
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.output_weights = [1 1 1];
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.output_scale = [1 -1];
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.output_names = {'a','b','c'};
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.feasibility_tolerance = -1;
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

isr = multioutput_configuration;
isr.active_learning.input_scale = 'unknown';
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidActiveLearningConfig');

end

function test_detailed_physical_configuration_is_accepted(test_case)

isr = physical_configuration;
validated = isymreg_validate_config(isr);

verifyEqual(test_case, ...
    validated.fitness.physical.monotonicity.constraints.direction, ...
    'decreasing');
verifyEqual(test_case,validated.fitness.physical.output_bounds.scale,[2 2]);
verifyEqual(test_case, ...
    size(validated.fitness.physical.dimensions.input_dimensions),[2 2]);
verifyEqual(test_case, ...
    size(validated.fitness.physical.conservation.linear.A),[1 2]);

end

function test_invalid_physical_shapes_and_indices_are_rejected(test_case)

isr = physical_configuration;
isr.fitness.physical.dimensions.input_dimensions = [1 0];
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidPhysicalConstraintConfig');

isr = physical_configuration;
isr.fitness.physical.monotonicity.constraints.output_index = 3;
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidPhysicalConstraintConfig');

isr = physical_configuration;
isr.fitness.physical.conservation.linear.A = 1;
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidPhysicalConstraintConfig');

isr = physical_configuration;
isr.fitness.physical.output_bounds.scale = [1 2 3];
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidPhysicalConstraintConfig');

isr = physical_configuration;
isr.fitness.physical.dimensions.output_dimensions = zeros(3,2);
verifyError(test_case,@() isymreg_validate_config(isr), ...
    'ISYMREG:InvalidPhysicalConstraintConfig');

end

function isr = multioutput_configuration

isr = isymreg_defaults;
inputs = [-1 0;0 1;1 2;2 3];
isr.userdata.xtrain = inputs;
isr.userdata.ytrain = [inputs(:,1)+inputs(:,2) inputs(:,1)-inputs(:,2)];
isr.userdata.xval = [];
isr.userdata.yval = [];
isr.userdata.xtest = [];
isr.userdata.ytest = [];
isr.nodes.inputs.names = {'x1','x2'};
isr.nodes.output.names = {'force','energy'};
isr.fitness.constraints.output_bounds = [-Inf Inf;-Inf Inf];

end

function isr = physical_configuration

isr = multioutput_configuration;
isr.fitness.physical.enable = true;
isr.fitness.physical.strict = true;
isr.fitness.physical.dimensions.enable = true;
isr.fitness.physical.dimensions.input_dimensions = [1 0;0 1];
isr.fitness.physical.dimensions.output_dimensions = [1 0;1 0];
isr.fitness.physical.dimensions.coefficient_policy = 'free';
isr.fitness.physical.monotonicity.enable = true;
isr.fitness.physical.monotonicity.constraints = struct( ...
    'input_index',1,'output_index',2,'direction',-1, ...
    'tolerance',0,'scale',1,'weight',1);
isr.fitness.physical.conservation.enable = true;
isr.fitness.physical.conservation.linear = struct( ...
    'name','balance','A',[1 -1],'b',0,'scale',1,'weight',1, ...
    'equation_weights',1);
isr.fitness.physical.output_bounds.enable = true;
isr.fitness.physical.output_bounds.scale = 2;
isr.fitness.constraints.output_bounds = [-10 10;-10 10];

end
