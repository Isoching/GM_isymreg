function treestr = isymreg_generate_tree(isr,fixedDepth)

if nargin < 2
    fixedDepth = 0;
end

maxDepth = isr.treedef.max_depth;
buildMethod = isr.treedef.build_method;
p_ERC = isr.nodes.const.p_ERC;
p_int = isr.nodes.const.p_int;
num_inp = isr.nodes.inputs.num_inp;
range = isr.nodes.const.range;
rangesize = isr.nodes.const.rangesize;
fi = isr.nodes.const.format;
ERCgenerated = false;
PRCgenerated = false;

afid_argt0  = isr.nodes.functions.afid_argt0;
afid_areq0  = isr.nodes.functions.afid_areq0;
arity_argt0 = isr.nodes.functions.arity_argt0;
fun_lengthargt0 = isr.nodes.functions.fun_lengthargt0;
fun_lengthareq0 = isr.nodes.functions.fun_lengthareq0;

if fixedDepth
    maxDepth = max(fixedDepth,1);
    buildMethod = 1;
end

if buildMethod == 3
    maxDepth = ceil(rand * isr.treedef.max_depth);
    buildMethod = ceil(rand * 2);
end

if isr.nodes.adf.use && rand <= isr.nodes.adf.p_gen

    treestr = ...
        ['(' ...
        isr.nodes.adf.use_seeds{ceil(rand*length(isr.nodes.adf.use_seeds))} ...
        ')'];

    if ~isempty(strfind(treestr,'?')), ERCgenerated = true; end
    if ~isempty(strfind(treestr,'#')), PRCgenerated = true; end

else
    treestr = '($)';
end

while true

    nodeTokenInd = strfind(treestr,'$');

    if isempty(nodeTokenInd)
        break
    end

    nodeToken = nodeTokenInd(1);

    treestr(nodeToken) = '@';

    left_seg = treestr(1:nodeToken);
    numOpen = numel(strfind(left_seg,'('));
    numClosed = numel(strfind(left_seg,')'));
    depth = numOpen - numClosed;

    if depth == 1 || (isr.nodes.adf.use && depth == 2)
        nodeType = 1;
        if maxDepth == 1
            nodeType = 2;
        end

    elseif buildMethod == 1 && depth < maxDepth
        nodeType = 1;

    elseif depth >= maxDepth
        nodeType = 2;
    else
        nodeType = ceil(rand * 2);
    end

    if nodeType == 1
        funChoice = ceil(rand * fun_lengthargt0);
        funName = afid_argt0(funChoice);
        numFunArgs = arity_argt0(funChoice);

        funRepStr = '';

        if isr.nodes.adf.use && isr.nodes.adf.arg_force

            adfind = strfind(isr.nodes.adf.seed_str, funName);
            if ~isempty(adfind)
                funRepStr = isr.nodes.adf.use_seeds{adfind(1)};

                if ~isempty(strfind(funRepStr,'?')), ERCgenerated = true; end
                if ~isempty(strfind(funRepStr,'#')), PRCgenerated = true; end
            end

        end

        if isempty(funRepStr)

            funRepStr = [funName '($'];
            if numFunArgs > 1
                for j=2:numFunArgs
                    funRepStr = [funRepStr ',$'];
                end
                funRepStr = [funRepStr ')'];
            else
                funRepStr = [funName '($)'];
            end
        end

        treestr = strrep(treestr,'@',funRepStr);

    elseif nodeType == 2

        if fun_lengthareq0 && (rand >= 0.5 || (num_inp==0 && p_ERC==0))

            funChoice = ceil(rand * fun_lengthareq0);
            funName = afid_areq0(funChoice);

            funRepStr = [funName '()'];

            treestr = strrep(treestr,'@',funRepStr);

        else

            term = false;

            if rand >= p_ERC
                term = true;
            end

            if term
                inpChoice = ceil(rand * num_inp);
                treestr = strrep(treestr,'@',['x' sprintf('%d',inpChoice)]);

            else

                if rand <= isr.nodes.pconst.p_PRC
                    tok = '#';
                    PRCgenerated = true;
                else
                    tok = '?';
                    ERCgenerated = true;
                end
                treestr = strrep(treestr,'@',tok);
            end
        end

    end

end

if ERCgenerated

    constInd = strfind(treestr,'?');
    numConstants = numel(constInd);

    const = rand(1,numConstants) * rangesize + range(1);

    if p_int
        ints = rand(1,numConstants) <= p_int;
        const(ints) = round(const(ints));
    else
        ints = zeros(1,numConstants);
    end

    for k=1:numConstants;

        if ints(k)
            arg = ['[' int2str(const(k)) ']'];
        else
            arg = ['[' sprintf(fi,const(k)) ']'];

        end

        main_tree = isymreg_extract_subtree(constInd(1),treestr);
        treestr = strrep(main_tree,'$',arg);
        constInd = strfind(treestr,'?');
    end

end

if PRCgenerated

    constInd = strfind(treestr,'#');
    numConstants = numel(constInd);
    PRCs = isr.nodes.pconst.set;
    numPRCs = length(PRCs);

    for k=1:numConstants
        myconst = PRCs(ceil(rand*numPRCs));
        arg = ['[' sprintf(fi,myconst) ']'];
    end

    for k=1:numConstants;

        main_tree = isymreg_extract_subtree(constInd(1),treestr);
        treestr = strrep(main_tree,'$',arg);
        constInd = strfind(treestr,'#');
    end

end

treestr = treestr(2:end-1);