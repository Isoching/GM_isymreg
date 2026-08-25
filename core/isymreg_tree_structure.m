function treestructure = isymreg_tree_structure(isr,expr)

nodes = isymreg_pick_node(expr,6,isr);
numnodes = length(nodes);

treestructure = cell(1,numnodes);

for i=1:numnodes

    node = struct;
    shortName = expr(nodes(i));
    node.id = i;

    floc = strfind(isr.nodes.functions.afid,shortName);

    if ~isempty(floc)
        node.name = lower(isr.nodes.functions.active_name_UC{floc});
    else

        [~,node.name] = isymreg_extract_subtree(nodes(i),expr);

        if node.name(1) == 'x'

            newnameInd = str2double(strrep(node.name,'x',''));
            if newnameInd <= numel(isr.nodes.inputs.names) && ~isempty(isr.nodes.inputs.names{newnameInd})
                node.name = isr.nodes.inputs.names{newnameInd};
            end

            if isr.info.toolbox.symbolic()
                node.name = isymreg_html_equation(isr,node.name);
            end

        elseif node.name(1) == '['
            newname = strrep(node.name,'[','');
            newname = strrep(newname,']','');

            if length(newname) > 6
                newname = newname(1:6);
            end
            node.name = newname;
        end
    end

    if node.id == 1
        node.parentId = [];

    else

        substring = expr(1:nodes(i)-1);
        len = length(substring);

        numClosed = 0;
        for j=len:-1:1
            if substring(j) =='(' && numClosed == 0
                node.parentId = find(nodes==(j-1));
                break
            elseif substring(j) == ')'
                numClosed = numClosed + 1;
            elseif substring(j) == '('
                numClosed = numClosed - 1;
            end

        end
    end
    treestructure{1,i} = node;
end