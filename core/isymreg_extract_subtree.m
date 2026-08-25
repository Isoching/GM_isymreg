function [mainTree,subTree] = isymreg_extract_subtree(index,parentExpr)

cnode = parentExpr(index);
iplus = index + 1;
iminus = index - 1;
endpos = numel(parentExpr);

if cnode == 'x'

    section = parentExpr(iplus:endpos);
    inp_comma_ind = strfind(section,',');
    inp_brack_ind = strfind(section,')');

    if isempty(inp_brack_ind) && isempty(inp_comma_ind)
        mainTree = '$';
        subTree = parentExpr;
    else
        inp_ind = sort([inp_brack_ind inp_comma_ind]);
        final_ind = inp_ind(1) + index;
        subTree = parentExpr(index:final_ind-1);
        mainTree = [parentExpr(1:iminus) '$' parentExpr(final_ind:endpos)];
    end

    return

elseif cnode == '['

    cl_sbr = strfind(parentExpr(iplus:endpos),']');
    final_ind = cl_sbr(1)+index;
    subTree = parentExpr(index:final_ind);
    mainTree = [parentExpr(1:iminus) '$' parentExpr(final_ind+1:endpos)];
    return

elseif cnode=='?'
    subTree = cnode;
    mainTree = parentExpr;
    mainTree(index) = '$';
    return

elseif cnode=='#'
    subTree = cnode;
    mainTree = parentExpr;
    mainTree(index) = '$';
    return

else

    search_seg = parentExpr(index:endpos);

    op = strfind(search_seg,'(');
    cl = strfind(search_seg,')');

    tr_op = op(2:end);
    l_tr_op = numel(tr_op);

    hibvec = tr_op-cl(1:l_tr_op);

    cl_ind = find(hibvec > 0);

    if isempty(cl_ind)
        j = cl(numel(op));
    else
        cl_ind = cl_ind(1);
        j = cl(cl_ind);
    end

    subTree = search_seg(1:j);
    mainTree = [parentExpr(1:iminus) '$'  parentExpr(j+index:endpos)];
    return
end