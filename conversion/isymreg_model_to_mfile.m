function isymreg_model_to_mfile(isr,ID,filename,useAlias)

if nargin < 2
    disp('Usage: isymreg_model_to_mfile(isr,selector,filename)');
    return;
end

if ~isymreg_is_regression_fitness(isr)
    error('isymreg_model_to_mfile supports multigene symbolic regression models only.');
end

if nargin < 3 || isempty(filename)
    filename = 'isymreg_model';
end

if nargin < 4 || isempty(useAlias)
    useAlias = false;
end

if ~ischar(filename)
    error('The filename parameter must be a string.');
end

if isr.info.toolbox.symbolic()

    exprSym = isymreg_model_to_symbolic(isr,ID,false,useAlias);

    if isempty(exprSym)
        error('Not a valid model ID or model selector');
    end

    vectorisedModelStr = ['ypred=' vectorize(exprSym)];

    pat='x(\d+)';
    vectorisedModelStr = regexprep(vectorisedModelStr,pat,'x(:,$1)');

    if strcmp(filename(end-1:end),'.m')
        filename = filename(1:end-2);
    end

    fid = fopen([filename '.m'],'w+');

    fprintf(fid,['function ypred=' filename '(x)']);
    fprintf(fid,'\n');
    fprintf(fid,'\n');

    if isr.nodes.adf.use
        for k=1:length(isr.nodes.adf.name)
            fprintf(fid,[isr.nodes.adf.name{k} '=' isr.nodes.adf.eval{k} ';']);
            fprintf(fid,'\n');
        end
        fprintf(fid,'\n');
    end

    fprintf(fid,[vectorisedModelStr ';']);
    fprintf(fid,'\n');
    fclose(fid);
    disp(['Model sucessfully written to ' filename '.m']);
else
    error('The Symbolic Math Toolbox is required to use this function.');
end
