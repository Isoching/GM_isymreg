function tests = test_isymreg_ast_cache

tests = functiontests(localfunctions);

function setupOnce(test_case)

test_case.TestData.original_path = path;
repository_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repository_root));

function teardownOnce(test_case)

path(test_case.TestData.original_path);

function test_encoded_decoded_and_infix_share_hash(test_case)

isr = base_isr;
[encoded_hash,encoded_canonical] = isymreg_expression_hash(isr,'c(x1,[2.0000])','encoded');
[decoded_hash,decoded_canonical] = isymreg_expression_hash(isr,'PLUS(x1,[2e0])','decoded');
[infix_hash,infix_canonical] = isymreg_expression_hash(isr,'x1 + 2','decoded');
verifyEqual(test_case,encoded_hash,decoded_hash);
verifyEqual(test_case,decoded_hash,infix_hash);
verifyEqual(test_case,encoded_canonical,decoded_canonical);
verifyEqual(test_case,decoded_canonical,infix_canonical);

function test_expression_order_remains_structural(test_case)

isr = base_isr;
first = isymreg_expression_hash(isr,'plus(x1,x2)','decoded');
second = isymreg_expression_hash(isr,'plus(x2,x1)','decoded');
subtract = isymreg_expression_hash(isr,'minus(x1,x2)','decoded');
verifyNotEqual(test_case,first,second);
verifyNotEqual(test_case,first,subtract);

function test_ast_evaluation_matches_direct_functions(test_case)

isr = complete_node_isr;
input_data = [-1 0.5 2;0.25 2 -0.5;1.5 -1 0.75];
names = isr.nodes.functions.name;
arities = isr.nodes.functions.arity;
expressions = cell(1,numel(names));
expected = zeros(size(input_data,1),numel(names));
for function_index = 1:numel(names)
    arguments = cell(1,arities(function_index));
    argument_text = cell(1,arities(function_index));
    for argument_index = 1:arities(function_index)
        input_index = mod(argument_index-1,size(input_data,2)) + 1;
        arguments{argument_index} = input_data(:,input_index);
        argument_text{argument_index} = ['x' sprintf('%d',input_index)];
    end
    expressions{function_index} = [names{function_index} '(' strjoin(argument_text,',') ')'];
    expected(:,function_index) = feval(str2func(names{function_index}),arguments{:});
end
[design_matrix,gene_outputs] = isymreg_evaluate_genes( ...
    isr,expressions,input_data,struct('use_cache',false,'expression_format','decoded'));
verifyEqual(test_case,gene_outputs,expected,'AbsTol',1e-12);
verifyEqual(test_case,design_matrix,[ones(size(input_data,1),1) expected],'AbsTol',1e-12);

function test_protected_outer_node_can_repair_intermediate(test_case)

isr = base_isr;
input_data = [1;2;3];
[~,gene_outputs] = isymreg_evaluate_genes(isr, ...
    {'pexp(rdivide(x1,[0]))','abs(sqrt([-1]))'},input_data, ...
    struct('use_cache',false,'expression_format','decoded'));
verifyEqual(test_case,gene_outputs(:,1),repmat(exp(60),3,1),'RelTol',1e-12);
verifyEqual(test_case,gene_outputs(:,2),ones(3,1),'AbsTol',1e-12);
verifyError(test_case,@() isymreg_evaluate_genes(isr,{'sqrt([-1])'},input_data, ...
    struct('use_cache',false,'expression_format','decoded')),'ISYMREG:InvalidGeneOutput');

function test_scalar_expansion_and_sparse_input(test_case)

isr = base_isr;
input_data = sparse([1 2;3 4;5 6]);
[design_matrix,gene_outputs] = isymreg_evaluate_genes( ...
    isr,{'sin([0])','plus(x1,x2)'},input_data,struct('use_cache',true,'reset_cache',true));
verifyEqual(test_case,gene_outputs(:,1),zeros(3,1));
verifyEqual(test_case,gene_outputs(:,2),full(sum(input_data,2)));
verifyEqual(test_case,design_matrix(:,2:end),gene_outputs);

function test_strict_syntax_and_input_bounds(test_case)

isr = base_isr;
verifyError(test_case,@() isymreg_compile_expression( ...
    isr,'system(x1)','decoded'),'ISYMREG:UnknownFunction');
verifyError(test_case,@() isymreg_compile_expression( ...
    isr,'plus(x1,[1]);plus(x1,[2])','decoded'),'ISYMREG:InvalidExpression');
verifyError(test_case,@() isymreg_compile_expression( ...
    isr,'plus(x1)','decoded'),'ISYMREG:InvalidExpressionArity');
verifyError(test_case,@() isymreg_evaluate_genes( ...
    isr,{'plus(x3,[1])'},ones(3,2),struct('use_cache',false)), ...
    'ISYMREG:InputDimensionMismatch');

function test_nested_adf_encoded_and_decoded(test_case)

isr = adf_isr;
input_data = [10 3;4 9;-2 5];
decoded = 'adf_outer([2],x1,x2)';
encoded = 'd([2],x1,x2)';
[~,decoded_output] = isymreg_evaluate_genes( ...
    isr,{decoded},input_data,struct('use_cache',false,'expression_format','decoded'));
[~,encoded_output] = isymreg_evaluate_genes( ...
    isr,{encoded},input_data,struct('use_cache',false,'expression_format','encoded'));
expected = 2 .* (input_data(:,2) - input_data(:,1));
verifyEqual(test_case,decoded_output,expected,'AbsTol',1e-12);
verifyEqual(test_case,encoded_output,expected,'AbsTol',1e-12);
verifyEqual(test_case,isymreg_expression_hash(isr,decoded,'decoded'), ...
    isymreg_expression_hash(isr,encoded,'encoded'));

function test_cyclic_adf_is_rejected(test_case)

isr = cyclic_adf_isr;
verifyError(test_case,@() isymreg_compile_expression( ...
    isr,'adf_one(x1)','decoded'),'ISYMREG:CyclicADF');

function test_gene_output_cache_hits_and_data_invalidation(test_case)

isr = base_isr;
expressions = {'plus(x1,[2])','plus(x1,[2])'};
first_context = struct('use_cache',true,'reset_cache',true,'cache_max_bytes',1024*1024);
[~,first_outputs,~,first_metadata] = isymreg_evaluate_genes( ...
    isr,expressions,(1:5)',first_context);
verifyEqual(test_case,first_metadata.cache.hit_mask,[false true]);
verifyEqual(test_case,first_metadata.cache.hits,1);
verifyEqual(test_case,first_metadata.cache.misses,1);
[~,second_outputs,~,second_metadata] = isymreg_evaluate_genes( ...
    isr,expressions,(1:5)',struct('use_cache',true,'cache_max_bytes',1024*1024));
verifyEqual(test_case,second_outputs,first_outputs);
verifyEqual(test_case,second_metadata.cache.hit_mask,[true true]);
[~,~,~,changed_metadata] = isymreg_evaluate_genes( ...
    isr,expressions,(2:6)',struct('use_cache',true,'cache_max_bytes',1024*1024));
verifyEqual(test_case,changed_metadata.cache.hit_mask,[false true]);

function test_cache_disable_and_capacity_are_respected(test_case)

isr = base_isr;
expression = {'plus(x1,[2])'};
disabled = struct('use_cache',false,'reset_cache',true);
[~,first,~,first_metadata] = isymreg_evaluate_genes(isr,expression,(1:4)',disabled);
[~,second,~,second_metadata] = isymreg_evaluate_genes(isr,expression,(1:4)',disabled);
verifyEqual(test_case,first,second);
verifyFalse(test_case,first_metadata.cache.enabled);
verifyEqual(test_case,second_metadata.cache.hits,0);
tiny = struct('use_cache',true,'reset_cache',true,'cache_max_bytes',1);
[~,~,~,tiny_first] = isymreg_evaluate_genes(isr,expression,(1:4)',tiny);
tiny.reset_cache = false;
[~,~,~,tiny_second] = isymreg_evaluate_genes(isr,expression,(1:4)',tiny);
verifyEqual(test_case,tiny_first.cache.hits,0);
verifyEqual(test_case,tiny_second.cache.hits,0);

function test_runcontrol_usecache_is_default(test_case)

isr = base_isr;
isr.runcontrol.usecache = false;
[~,~,~,metadata] = isymreg_evaluate_genes( ...
    isr,{'plus(x1,[1])'},(1:3)',struct('reset_cache',true));
verifyFalse(test_case,metadata.cache.enabled);

function isr = base_isr

names = {'times','minus','plus','rdivide','power','sin','cos','sqrt','abs','pexp','pdiv','plog'};
arities = [2 2 2 2 2 1 1 1 1 1 2 1];
isr = configured_isr(names,arities);

function isr = complete_node_isr

names = {'add3','cube','gauss','gth','iflte','isymreg_logic_and', ...
    'isymreg_logic_not','isymreg_logic_or','lth','maxx','minx','mult3', ...
    'neg','negexp','pdiv','pexp','plog','psqroot','square','step','thresh'};
arities = [3 1 1 2 4 2 1 2 2 2 2 3 1 1 2 1 1 1 1 1 2];
isr = configured_isr(names,arities);

function isr = adf_isr

names = {'minus','times','adf_inner','adf_outer'};
arities = [2 2 2 3];
isr = configured_isr(names,arities);
isr.nodes.adf.use = true;
isr.nodes.adf.name = {'adf_inner','adf_outer'};
isr.nodes.adf.expr = {'minus($2,$1)','times(adf_inner($1,$2),#3)'};
isr.nodes.adf.active = [true true];

function isr = cyclic_adf_isr

names = {'plus','adf_one','adf_two'};
arities = [2 1 1];
isr = configured_isr(names,arities);
isr.nodes.adf.use = true;
isr.nodes.adf.name = {'adf_one','adf_two'};
isr.nodes.adf.expr = {'adf_two($1)','adf_one($1)'};
isr.nodes.adf.active = [true true];

function isr = configured_isr(names,arities)

identifiers = setdiff('a':'z','eijx','stable');
isr.nodes.functions.name = names;
isr.nodes.functions.arity = arities;
isr.nodes.functions.active = true(1,numel(names));
isr.nodes.functions.num_active = numel(names);
isr.nodes.functions.afid = identifiers(1:numel(names));
isr.nodes.functions.active_name_UC = cellfun(@upper,names,'UniformOutput',false);
isr.nodes.functions.pure = true(1,numel(names));
isr.nodes.adf.use = false;
isr.nodes.adf.name = {};
isr.nodes.adf.expr = {};
isr.nodes.adf.active = [];
isr.runcontrol.usecache = true;
