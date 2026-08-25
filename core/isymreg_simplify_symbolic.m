function symOut = isymreg_simplify_symbolic(symIn,numSteps,verOld,fastMode,seconds)

if nargin < 4 || isempty(fastMode)
    fastMode = false;
end

if nargin < 5 || isempty(seconds)
    seconds = '0.1';
end

try
    if verOld
        symOut = simplify(symIn);
    else

        if fastMode

            symOut = evalin(symengine,['symbolic:simplify(' char(symIn) ')']);
        else

            symOut = evalin(symengine,['symbolic:Simplify(' char(symIn) ',Seconds = ' num2str(seconds) ', Steps = ' num2str(numSteps) ')']);
        end
    end
catch
    symOut = symIn;
end