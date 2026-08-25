function [fcn, newexpr, args, seed] = isymreg_parse_adf(expr, opt)

if ~isa(expr,'char')
    error('Expression must be a character array describing an ADF function.');
end

if nargin < 2
    opt = 's';
end

argname = 'x';
argind = 1;
seed = '';
newexpr = expr;

regex = '[\$\#\?][0-9]+';
params = unique(regexp(expr, regex, 'match'));

for k=1:length(params)

    oldarg = params{k};
    newexpr = strrep(newexpr, oldarg, [argname num2str(argind)]);
    argind = argind + 1;

    seed = [seed oldarg(1) ','];
end

if argind == 1
    error('The ADF must have at least one input argument.');
end

seed = ['(' seed(1:end-1) ')'];

args = '';
for k=1:(argind-1)
   args = [args argname num2str(k) ','];
end

args = ['(' args(1:end-1) ')'];
myfun = ['@' args ' ' newexpr];

switch lower(opt)
    case 's'
        fcn = myfun;
    case 'f'
        fcn = str2func(myfun);
    otherwise
        error('Unknown option given in second argument.');
end

end
