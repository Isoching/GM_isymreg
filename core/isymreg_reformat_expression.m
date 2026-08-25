function refexpr = isymreg_reformat_expression(isr,expr,useAlias)

if nargin < 2
    disp('Usage: formatted = isymreg_reformat_expression(isr,expression)');
    return;
end

if nargin < 3 || isempty(useAlias)
   useAlias = true;
end

if ~iscell(expr)
    array_in = {expr};
else
    array_in = expr;
end

len = length(array_in);
refexpr = cell(1,len);

isr = addPower(isr);
isr = addTimes(isr);
isr = addexp(isr);

for j=1:len

    tempstr = array_in{j};

    if ~ (tempstr(1) == 'x')

        tempstr = func2power(tempstr,isr);

        tempstr = mult3_2times(tempstr,isr);

        tempstr = add3_2plus(tempstr,isr);

        tempstr = neg2_minus1times(tempstr,isr);

        tempstr = negexp_2exptimes(tempstr,isr);

        tempstr = isymreg_prefix_to_infix(tempstr,isr);

        for i=1:length(isr.nodes.functions.afid)

            func = isr.nodes.functions.active_name_UC{i};
            id = isr.nodes.functions.afid(i);

            if strcmpi(func,'times')
                tempstr = strrep(tempstr,id,'*');
            elseif strcmpi(func,'minus')
                tempstr = strrep(tempstr,id,'-');
            elseif strcmpi(func,'plus')
                tempstr = strrep(tempstr,id,'+');
            elseif strcmpi(func,'rdivide')
                tempstr = strrep(tempstr,id,'/');
            elseif strcmpi(func,'power')
                tempstr = strrep(tempstr,id,'^');
            end
        end

        tempstr = isymreg_tree_to_eval_string({tempstr},isr);
        tempstr = tempstr{1};

        tempstr = strrep(tempstr,'[','');
        tempstr = strrep(tempstr,']','');
    else
        tempstr = ['(' tempstr ')'];
    end

    if useAlias && ~isempty(isr.nodes.inputs.names)
        varInds = find(~cellfun(@isempty,isr.nodes.inputs.namesPlain));
        for i = 1:numel(varInds)

            tempstr = strrep(tempstr,['(x' int2str(varInds(i)) ')'],...
                ['(' strtrim(isr.nodes.inputs.namesPlain{varInds(i)}) ')']);

            tempstr = strrep(tempstr,['(x' int2str(varInds(i)) ','],...
                ['(' strtrim(isr.nodes.inputs.namesPlain{varInds(i)}) ',']);

            tempstr = strrep(tempstr,[',x' int2str(varInds(i))],...
                [',' strtrim(isr.nodes.inputs.namesPlain{varInds(i)})]);

        end
    end
    refexpr{j} = tempstr;
end

if ~iscell(expr)
    refexpr = refexpr{1};
end

function isr = addPower(isr)

powerloc = find(strcmp(isr.nodes.functions.active_name_UC,'POWER'));

if isempty(powerloc)
    isr.nodes.functions.afid = [isr.nodes.functions.afid '@'];
    isr.nodes.functions.active_name_UC{isr.nodes.functions.num_active + 1} = 'POWER';
    isr.nodes.functions.num_active = isr.nodes.functions.num_active + 1;
    isr.nodes.functions.arity_argt0(isr.nodes.functions.num_active) = 2;
    isr.nodes.functions.afid_argt0(isr.nodes.functions.num_active) = '@';
end

function isr = addexp(isr)

exploc = find(strcmp(isr.nodes.functions.active_name_UC,'EXP'));

if isempty(exploc)
    isr.nodes.functions.afid=[isr.nodes.functions.afid '%'];
    isr.nodes.functions.active_name_UC{isr.nodes.functions.num_active +1} = 'EXP';
    isr.nodes.functions.num_active = isr.nodes.functions.num_active + 1;
    isr.nodes.functions.arity_argt0(isr.nodes.functions.num_active) = 1;
    isr.nodes.functions.afid_argt0(isr.nodes.functions.num_active)='%';
end

function isr=addTimes(isr)

timesloc = find(strcmp(isr.nodes.functions.active_name_UC,'TIMES'));

if isempty(timesloc)
    isr.nodes.functions.afid=[isr.nodes.functions.afid '&'];
    isr.nodes.functions.active_name_UC{isr.nodes.functions.num_active+1} = 'TIMES';
    isr.nodes.functions.num_active = isr.nodes.functions.num_active + 1;
    isr.nodes.functions.arity_argt0(isr.nodes.functions.num_active) = 2;
    isr.nodes.functions.afid_argt0(isr.nodes.functions.num_active) = '&';
end

function strOut = mult3_2times(strIn,isr)

strOut = strIn;

mult3loc = find(strcmp(isr.nodes.functions.active_name_UC,'MULT3'));
if isempty(mult3loc)
    return
end

timesloc = find(strcmp(isr.nodes.functions.active_name_UC,'TIMES'));
if isempty(timesloc)
    return
end

mult3node = isr.nodes.functions.afid(mult3loc);
timesnode = isr.nodes.functions.afid(timesloc);

mult3inds = strfind(strIn,mult3node);
num2replace = numel(mult3inds);

for i=1:num2replace;

    mult3inds = strfind(strOut,mult3node);
    node = mult3inds(1);

    [main,subtree] = isymreg_extract_subtree(node,strOut);

    argInds = isymreg_pick_node(subtree,6,isr);
    argInd1 = argInds(2);

    [r1,arg1] = isymreg_extract_subtree(argInd1,subtree);

    argInds = isymreg_pick_node(r1,6,isr);
    argInd2 = argInds(2);

    [r2,arg2] = isymreg_extract_subtree(argInd2,r1);

    argInds = isymreg_pick_node(r2,6,isr);
    argInd3 = argInds(2);
    [~,arg3] = isymreg_extract_subtree(argInd3,r2);

    newtree = [timesnode '(' timesnode '(' arg1 ',' arg2 '),' arg3 ')'];
    strOut = strrep(main,'$',newtree);

end

function strOut = neg2_minus1times(strIn,isr)

strOut = strIn;

negloc = find(strcmp(isr.nodes.functions.active_name_UC,'NEG'));
if isempty(negloc)
    return
end

timesloc = find(strcmp(isr.nodes.functions.active_name_UC,'TIMES'));
if isempty(timesloc)
    return
end

negnode = isr.nodes.functions.afid(negloc);
timesnode = isr.nodes.functions.afid(timesloc);

neginds = strfind(strIn,negnode);
num2replace = numel(neginds);

for i=1:num2replace

    neginds = strfind(strOut,negnode);
    node = neginds(1);

    [main,subtree] = isymreg_extract_subtree(node,strOut);

    argInds = isymreg_pick_node(subtree,6,isr);
    argInd1 = argInds(2);

    [~,arg1] = isymreg_extract_subtree(argInd1,subtree);

    newtree = [timesnode '([-1],' arg1 ')'];
    strOut = strrep(main,'$',newtree);
end

function strOut = negexp_2exptimes(strIn,isr)

strOut = strIn;

negexploc = find(strcmp(isr.nodes.functions.active_name_UC,'NEGEXP'));
if isempty(negexploc)
    return
end

exploc = find(strcmp(isr.nodes.functions.active_name_UC,'EXP'));
if isempty(exploc)
    return
end

timesloc = find(strcmp(isr.nodes.functions.active_name_UC,'TIMES'));
if isempty(timesloc)
    return
end

negexpnode = isr.nodes.functions.afid(negexploc);
timesnode = isr.nodes.functions.afid(timesloc);
expnode = isr.nodes.functions.afid(exploc);

negexpinds = strfind(strIn,negexpnode);
num2replace = numel(negexpinds);

for i=1:num2replace

    negexpinds = strfind(strOut,negexpnode);
    node = negexpinds(1);

    [main,subtree] = isymreg_extract_subtree(node,strOut);

    argInds = isymreg_pick_node(subtree,6,isr);
    argInd1 = argInds(2);

    [~,arg1] = isymreg_extract_subtree(argInd1,subtree);

    newtree = [expnode '(' timesnode '([-1],' arg1 '))'];
    strOut = strrep(main,'$',newtree);
end

function strOut = add3_2plus(strIn,isr)

strOut = strIn;

add3loc = find(strcmp(isr.nodes.functions.active_name_UC,'ADD3'));
if isempty(add3loc)
    return
end

plusloc = find(strcmp(isr.nodes.functions.active_name_UC,'PLUS'));
if isempty(plusloc)
    return
end

add3node = isr.nodes.functions.afid(add3loc);
plusnode = isr.nodes.functions.afid(plusloc);

add3inds = strfind(strIn,add3node);
num2replace = numel(add3inds);

for i=1:num2replace;

    add3inds = strfind(strOut,add3node);
    node = add3inds(1);

    [main,subtree] = isymreg_extract_subtree(node,strOut);

    argInds = isymreg_pick_node(subtree,6,isr);
    argInd1 = argInds(2);

    [r1,arg1] = isymreg_extract_subtree(argInd1,subtree);

    argInds = isymreg_pick_node(r1,6,isr);
    argInd2 = argInds(2);

    [r2,arg2] = isymreg_extract_subtree(argInd2,r1);

    argInds = isymreg_pick_node(r2,6,isr);
    argInd3 = argInds(2);
    [~,arg3] = isymreg_extract_subtree(argInd3,r2);

    newtree = [plusnode '(' plusnode '(' arg1 ',' arg2 '),' arg3 ')'];
    strOut = strrep(main,'$',newtree);

end

function strOut = func2power(strIn,isr)

powerloc = find(strcmp(isr.nodes.functions.active_name_UC,'POWER'));

if isempty(powerloc)
    return
end

powernode = isr.nodes.functions.afid(powerloc);
inds = isymreg_pick_node(strIn,7,isr);

if inds(1) == -1
    strOut = strIn;
    return;
end
numNodes = numel(inds);

for i=1:numNodes
    inds = isymreg_pick_node(strIn,7,isr);
    ournode = strIn(inds(1));
    ournodeloc = strfind(isr.nodes.functions.afid,ournode);
    funcname = isr.nodes.functions.active_name_UC{ournodeloc};

    [main,sub_tree] = isymreg_extract_subtree(inds(1),strIn);

    keynode_ind = isymreg_pick_node(sub_tree,6,isr);
    keynode_ind = keynode_ind(2);

    [~,arg1] = isymreg_extract_subtree(keynode_ind,sub_tree);

    if strcmpi(funcname,'cube')
        newtree = [powernode '(' arg1 ',[3])'];
    elseif strcmpi(funcname,'square')
        newtree = [powernode '(' arg1 ',[2])'];
    end

    strIn = strrep(main,'$',newtree);
end
strOut = strIn;
