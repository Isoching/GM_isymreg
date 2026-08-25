function [exprMut,mutation_type] = isymreg_mutate_tree(expr,isr,mutation_type)

if nargin < 3 || isempty(mutation_type)
    rnum = rand;
    mutation_type = find(rnum <= isr.operators.mutation.cumsum_mutate_par,1);
else
    validateattributes(mutation_type,{'numeric'}, ...
        {'scalar','real','finite','integer','>=',1,'<=',6});
end

while true

    if mutation_type == 1

        position = isymreg_pick_node(expr,0,isr);

        maintree = isymreg_extract_subtree(position,expr);

        depth = ceil(rand*isr.treedef.max_mutate_depth);
        newtree = isymreg_generate_tree(isr,depth);

        exprMut = strrep(maintree,'$',newtree);

        break;

    elseif mutation_type == 2

        position = isymreg_pick_node(expr,4,isr);

        if position == -1
            mutation_type = 1;
            continue;
        else
            maintree = isymreg_extract_subtree(position,expr);
            exprMut = strrep(maintree,'$',['x' ...
                sprintf('%d',ceil(rand*isr.nodes.inputs.num_inp))]);
            break;
        end

    elseif mutation_type == 3

        position = isymreg_pick_node(expr,3,isr);

        if position == -1
            mutation_type = 1;
            continue;
        else

            [maintree,subtree] = isymreg_extract_subtree(position,expr);

            oldconst = sscanf(subtree(2:end-1),'%f');
            newconst = oldconst + (randn*isr.operators.mutation.gaussian.std_dev);

            if newconst == fix(newconst)
                newtree = ['[' sprintf('%.0f',newconst) ']'];
            else
                newtree = ['[' sprintf(isr.nodes.const.format,newconst) ']'];
            end

            exprMut = strrep(maintree,'$',newtree);
            break

        end

    elseif mutation_type == 4

        position = isymreg_pick_node(expr,3,isr);

        if position == -1
            mutation_type = 1;
            continue;
        else
            maintree = isymreg_extract_subtree(position,expr);
            exprMut = strrep(maintree,'$','[0]');
            break
        end

    elseif mutation_type == 5
        position = isymreg_pick_node(expr,3,isr);

        if position == -1
            mutation_type = 1;
            continue;
        else
            maintree = isymreg_extract_subtree(position,expr);

            const = rand*(isr.nodes.const.range(2) - isr.nodes.const.range(1)) + isr.nodes.const.range(1);

            if const == fix(const)
                arg = ['[' sprintf('%.0f',const) ']'];
            else
                arg = ['[' sprintf(isr.nodes.const.format,const) ']'];
            end

            exprMut = strrep(maintree,'$',arg);
            break
        end

    elseif mutation_type == 6

        position = isymreg_pick_node(expr,3,isr);

        if position == -1
            mutation_type = 1;
            continue;
        else
            maintree = isymreg_extract_subtree(position,expr);
            exprMut = strrep(maintree,'$','[1]');
            break
        end
    end
end
