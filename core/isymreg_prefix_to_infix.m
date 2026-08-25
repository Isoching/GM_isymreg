function [sendup,status] = isymreg_prefix_to_infix(expr,isr)

ind = isymreg_pick_node(expr,6,isr);
if isempty(ind)
    sendup = expr;
    status = 0;
    return
end

ind = ind(1);

try
    args = isr.nodes.functions.arity_argt0(strfind(isr.nodes.functions.afid,expr(ind)));
    if isempty(args)

        sendup = expr;
        status = 0;
        return;
    end
catch

    sendup = expr;
    status = 0;
    return;
end

if args == 1

    [~,subtree] = isymreg_extract_subtree(ind,expr);
    node = subtree(1);

    keynodeInd = isymreg_pick_node(subtree,6,isr);
    keynodeInd = keynodeInd(2);

    [~,arg1] = isymreg_extract_subtree(keynodeInd,subtree);

    [rec1,rec1_status] = isymreg_prefix_to_infix(arg1,isr);

    if rec1_status==1
        arg1 = rec1;
    end

    sendup = [node '(' arg1 ')'];
    status = 1;

elseif args > 2

    [~,subtree] = isymreg_extract_subtree(ind,expr);
    node = subtree(1);

    keynodeInd = isymreg_pick_node(subtree,6,isr);
    keynodeInd = keynodeInd(2);

    [remainder,arg1] = isymreg_extract_subtree(keynodeInd,subtree);

    keynodeInd = isymreg_pick_node(remainder,6,isr);
    tokenInd = strfind(remainder,'$');

    keynodeLoc = find(keynodeInd > tokenInd);
    keynodeInd = keynodeInd(keynodeLoc);
    keynode_ind_1 = keynodeInd(1);
    [remainder2,arg2] = isymreg_extract_subtree(keynode_ind_1,remainder);

    keynodeInd = isymreg_pick_node(remainder2,6,isr);
    tokenInd = strfind(remainder2,'$');

    keynodeLoc = find(keynodeInd > max(tokenInd));
    keynodeInd = keynodeInd(keynodeLoc);
    keynode_ind_1 = keynodeInd(1);
    [remainder3,arg3] = isymreg_extract_subtree(keynode_ind_1,remainder2);

    [rec1,rec1_status] = isymreg_prefix_to_infix(arg1,isr);
    [rec2,rec2_status] = isymreg_prefix_to_infix(arg2,isr);
    [rec3,rec3_status] = isymreg_prefix_to_infix(arg3,isr);

    if rec1_status==1
        arg1 = rec1;
    end

    if rec2_status==1
        arg2 = rec2;
    end

    if rec3_status==1
        arg3 = rec3;
    end

    sendup = [node '(' arg1 ',' arg2 ',' arg3 ')'];
    status = 1;

    if args > 3

        keynodeInd = isymreg_pick_node(remainder3,6,isr);
        tokenInd = strfind(remainder3,'$');

        keynodeLoc = find(keynodeInd > max(tokenInd));
        keynodeInd = keynodeInd(keynodeLoc);
        keynode_ind_1 = keynodeInd(1);
        [~,arg4] = isymreg_extract_subtree(keynode_ind_1,remainder3);
        [rec4,rec4_status] = isymreg_prefix_to_infix(arg4,isr);

        if rec4_status==1
            arg4 = rec4;
        end

        sendup = [node '(' arg1 ',' arg2 ',' arg3 ',' arg4 ')'];
        status = 1;
    end

else

    ind = isymreg_pick_node(expr,6,isr);

    [maintree,subtree] = isymreg_extract_subtree(ind,expr);
    node = subtree(1);

    keynodeInd = isymreg_pick_node(subtree,6,isr);
    keynodeInd = keynodeInd(2);

    [remainder,arg1] = isymreg_extract_subtree(keynodeInd,subtree);

    keynodeInd = isymreg_pick_node(remainder,6,isr);
    tokenInd = strfind(remainder,'$');

    keynodeLoc = find(keynodeInd>tokenInd);
    keynodeInd = keynodeInd(keynodeLoc);
    keynode_ind_1 = keynodeInd(1);
    [~,arg2] = isymreg_extract_subtree(keynode_ind_1,remainder);

    [rec1,rec1_status] = isymreg_prefix_to_infix(arg1,isr);
    [rec2,rec2_status] = isymreg_prefix_to_infix(arg2,isr);

    if rec1_status==1
        arg1 = rec1;
    end

    if rec2_status==1
        arg2 = rec2;
    end

    afid_ind = strfind(isr.nodes.functions.afid, node);
    nodename = isr.nodes.functions.active_name_UC{afid_ind};

    if strcmpi(nodename,'times') || strcmpi(nodename,'minus') ||  ...
            strcmpi(nodename,'plus') || strcmpi(nodename,'rdivide') || strcmpi(nodename,'power')

        sendup = ['(' arg1 ')' node '(' arg2 ')'];
    else
        sendup = [node '(' arg1 ',' arg2 ')'];
    end
    sendup = strrep(maintree,'$',sendup);

    status = 1;
end