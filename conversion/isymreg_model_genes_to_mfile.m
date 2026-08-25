function isymreg_model_genes_to_mfile(isr,ID,filename,useAlias)

if nargin < 2
    disp('Usage: isymreg_model_genes_to_mfile(isr,selector,filename)');
    return;
end

if nargin<3 || isempty(filename)
    filename = 'isymreg_genes_model';
end

if nargin<4 || isempty(useAlias)
    useAlias = false;
end

if ~ischar(filename)
    error('The filename parameter must be a string.');
end

if isr.info.toolbox.symbolic()

    disp('Simplifying model...');

    [~,genes_sym] = isymreg_format_model(isr,ID,false,true,false,useAlias);

    pat='x(\d+)';
    numGenes = numel(genes_sym);
    vectorModelStr = cell(numGenes,1);

    for i=1:numGenes

        vectorModelStr{i}=['ygenes(:,' num2str(i) ')=' vectorize(genes_sym{i})];

        vectorModelStr{i} = regexprep(vectorModelStr{i},pat,'x(:,$1)');
    end

    if strcmp(filename(end-1:end),'.m')
        filename = filename(1:end-2);
    end

    fid = fopen([filename '.m'],'w+');

    fprintf(fid,['function [ypred,ygenes]=' filename '(x)']);
    fprintf(fid,'\n');
    fprintf(fid,'\n');

    fprintf(fid, ['\nygenes = zeros(size(x,1),' num2str(numGenes)  ');\n']);

    for i=1:numGenes
        fprintf(fid,[vectorModelStr{i} ';']);
        fprintf(fid,'\n');
    end

    fprintf(fid, '\nypred = sum(ygenes,2);');
    fclose(fid);

    disp(['Model sucessfully written to ' filename '.m']);
else
    error('The Symbolic Math Toolbox is required to use this function.');
end
