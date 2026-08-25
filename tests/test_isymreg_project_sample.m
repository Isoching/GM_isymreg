function tests = test_isymreg_project_sample

tests = functiontests(localfunctions);

function setupOnce(test_case)

test_case.TestData.original_path = path;
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

function teardownOnce(test_case)

path(test_case.TestData.original_path);

function test_canonical_sample_contract(test_case)

sample = isymreg_load_project_sample();
verifySize(test_case,sample.decision_values,[3000 8]);
verifySize(test_case,sample.feature_values,[3000 15]);
verifySize(test_case,sample.response_values,[3000 3]);
verifyEqual(test_case,numel(sample.indices.development),2400);
verifyEqual(test_case,numel(sample.indices.test),600);
verifyEmpty(test_case,intersect(sample.indices.development,sample.indices.test));
verifyEqual(test_case,sample.audit.effective_rank,15);
verifyEqual(test_case,sample.audit.condition_number,29.38,'AbsTol',1e-8);
verifyEqual(test_case,sample.removed_features,{'dP_star','dT_star'});
verifyFalse(test_case,any(ismember(sample.feature_names,sample.removed_features)));

function test_sample_configuration_uses_locked_partitions(test_case)

isr = isymreg_project_sample_config(isymreg_defaults(),'CU','test');
sample = isymreg_load_project_sample();
verifySize(test_case,isr.userdata.xtrain,[1920 15]);
verifySize(test_case,isr.userdata.xval,[480 15]);
verifySize(test_case,isr.userdata.xtest,[600 15]);
verifyEqual(test_case,isr.nodes.inputs.names,sample.feature_names);

function test_fair_budget_configuration(test_case)

isr = isymreg_project_sample_config(isymreg_defaults(),'CU','fair_budget');
verifyEqual(test_case,isr.runcontrol.pop_size,100);
verifyEqual(test_case,isr.runcontrol.num_gen,30);
verifyEqual(test_case,isr.runcontrol.runs,1);
verifyEqual(test_case,isr.nodes.functions.name,{'times','minus','plus','square'});
verifyEqual(test_case,isr.treedef.max_depth,4);
verifyEqual(test_case,isr.genes.max_genes,5);
verifyTrue(test_case,isr.selection.environmental.enable);
verifyFalse(test_case,isr.evolution.refinement.enable);
verifyFalse(test_case,isr.evolution.annealing.enable);
verifyTrue(test_case,isr.evolution.diversity_recovery.enable);
verifyEqual(test_case,isr.evolution.diversity_recovery.feature_seed_fraction,0.5);
verifyEqual(test_case,isr.evolution.operator_adaptation.reproduction_reward_weight,0);
verifyFalse(test_case,isr.runcontrol.parallel.enable);
verifyFalse(test_case,isr.runcontrol.parallel.auto);

function test_wall_clock_configuration(test_case)

isr = isymreg_project_sample_config(isymreg_defaults(),'CU','wall_clock');
verifyEqual(test_case,isr.runcontrol.pop_size,100);
verifyEqual(test_case,isr.runcontrol.num_gen,1000000);
verifyEqual(test_case,isr.runcontrol.timeout,60);
verifyEqual(test_case,isr.nodes.functions.name,{'times','minus','plus','square'});
verifyTrue(test_case,isr.selection.environmental.enable);
verifyFalse(test_case,isr.evolution.refinement.enable);
verifyFalse(test_case,isr.evolution.annealing.enable);
verifyFalse(test_case,isr.runcontrol.parallel.enable);

function test_figure_two_exports(test_case)

output_folder = tempname;
mkdir(output_folder);
cleanup = onCleanup(@() remove_output_folder(output_folder));
files = isymreg_generate_figure_2(output_folder);
verifyTrue(test_case,exist(files.png,'file') == 2);
verifyTrue(test_case,exist(files.pdf,'file') == 2);
verifyTrue(test_case,exist(files.spearman,'file') == 2);
verifyTrue(test_case,exist(files.singular_values,'file') == 2);
verifyTrue(test_case,exist(files.summary,'file') == 2);
summary = readtable(files.summary);
verifyEqual(test_case,summary.EffectiveRank,15);
verifyEqual(test_case,summary.ConditionNumber,29.38,'AbsTol',1e-8);
clear cleanup

function remove_output_folder(output_folder)

if exist(output_folder,'dir') == 7
    rmdir(output_folder,'s');
end
