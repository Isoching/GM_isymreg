function position = isymreg_pick_node(expr,nodetype,isr)

x = strrep(expr,'[-','["');

if nodetype == 0

    xd = double(x);
    ind = find((xd <= 122 & xd >= 97) | xd==91);

elseif nodetype == 3

    ind = strfind(x,'[');

elseif nodetype == 4

    ind = strfind(x,'x');

elseif nodetype == 5

    idcount = 0; ind = [];
    for i=1:numel(isr.nodes.functions.name)

        if isr.nodes.functions.active(i)
            idcount = idcount+1;
            func = isr.nodes.functions.name{i};

            if strcmpi(func,'times') || strcmpi(func,'plus') ...
                    || strcmpi(func,'minus') || strcmpi(func,'rdivide') || strcmpi(func,'power')
                id = isr.nodes.functions.afid(idcount);

                ind = [ind strfind(x,id)];
            end

        end
    end
    position = sort(ind);
    return

elseif nodetype == 6

    temp_ind = find(double(x)<=122 & double(x)>=97);

    temp_ind = [temp_ind strfind(x,'@')];

    temp_ind = [temp_ind strfind(x,'&')];

    temp_ind = [temp_ind strfind(x,'%')];

    ind = [temp_ind strfind(x,'[')];

    position = sort(ind);
    return

elseif nodetype == 7

    idcount = 0;ind = [];
    for i=1:numel(isr.nodes.functions.name)

        if isr.nodes.functions.active(i)
            idcount = idcount+1;
            func = isr.nodes.functions.name{i};

            if strcmpi(func,'square') || strcmpi(func,'cube')
                id = isr.nodes.functions.afid(idcount);

                ind = [ind strfind(x,id)];
            end

        end
    end
    if isempty(ind)
        position = -1;
    else
        position = ind;
    end
    return;

end

num_nodes = numel(ind);

if ~num_nodes
    position = -1;
    return;
else

    fun_choice = ceil(rand*num_nodes);
    position = ind(fun_choice);
end