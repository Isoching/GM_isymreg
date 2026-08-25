function isymreg_draw_trees(isr,ID,reportName,font,nodeTextColor,connectionLineStyle,nodeBorderStyle,nodeColor1,nodeColor2,boxShadow)

if nargin < 2
    disp('Basic usage is DRAWTREES(ISYMREG,ID) where ID is a population member identifier, e.g.');
    disp('DRAWTREES(ISYMREG,26) or');
    disp('DRAWTREES(ISYMREG,''BEST'')');
    disp('DRAWTREES(ISYMREG,''VALBEST'')');
    disp('DRAWTREES(ISYMREG,''TESTBEST'')');
    return;
end

if nargin < 3 || isempty(reportName)
    reportName = 'trees';
end

if nargin < 4 || isempty(font)
    font = 'Open Sans';
end

if nargin < 5 || isempty(nodeTextColor)
    nodeTextColor = 'black';
end

if nargin < 6 || isempty(connectionLineStyle)
    connectionLineStyle= '2px solid black';
end

if nargin < 7 || isempty(nodeBorderStyle)
    nodeBorderStyle = '2px solid black';
end

if nargin < 8 || isempty(nodeColor1)
    nodeColor1 = 'white';
end

if nargin < 9 || isempty(nodeColor2)
    nodeColor2 = 'white';
end

if nargin < 10 || isempty(boxShadow)
    boxShadow = false;
end

if ~isempty(isr.userdata.name)
    setname = ['Data: ' isr.userdata.name];
else
    setname = '';
end

if isa(ID,'struct') && isfield(ID,'valid')

    isr_model = ID;
    dispId = 'user model';

elseif isnumeric(ID)

    if ID > isr.runcontrol.pop_size || ID < 1
        error('Supplied numeric individual identifier is invalid.');
    end

    isr_model.genes.geneStrs = isr.pop{ID};
    isr_model.genes.num_genes =  numel(isr_model.genes.geneStrs);
    dispId = num2str(ID);

elseif ischar(ID) && strcmpi(ID,'best')

    isr_model.genes.geneStrs = isr.results.best.individual;
    isr_model.genes.num_genes =  numel(isr_model.genes.geneStrs);
    dispId = ID;

elseif ischar(ID) && strcmpi(ID,'valbest')

    if ~isfield(isr.results,'valbest')
        disp('No validation data was found. Try isymreg_draw_trees(isr,''best'') instead.');
        return;
    end

    isr_model.genes.geneStrs = isr.results.valbest.individual;
    isr_model.genes.num_genes =  numel(isr_model.genes.geneStrs);
    dispId = ID;

elseif ischar(ID) && strcmpi(ID,'testbest')

    if ~isfield(isr.results,'testbest')
        disp('No test data was found. Try isymreg_draw_trees(isr,''best'') instead.');
        return;
    end

    isr_model.genes.geneStrs = isr.results.testbest.individual;
    isr_model.genes.num_genes =  numel(isr_model.genes.geneStrs);
    dispId = ID;

elseif iscell(ID) && ischar(ID{1})

    isr_model.genes.geneStrs = ID;
    isr_model.genes.num_genes = numel(ID);
    dispId = 'Cell array of encoded trees';

elseif ischar(ID)

    isr_model.genes.geneStrs = {ID};
    isr_model.genes.num_genes = 1;
    dispId = ID;

else
    error('Invalid selection.');
end

if ~ischar(reportName)
    error('The reportname parameter must be a string.');
end

htmlFileName = [reportName '.htm'];
fid = fopen(htmlFileName,'wt+');

if fid == -1
    error(['Could not open the file ' htmlFileName ' for writing.']);
end

fprintf(fid,'<!DOCTYPE html>');
fprintf(fid,'\n');
fprintf(fid,'<html lang="en">\n');
fprintf(fid,'<head>\n');
fprintf(fid,'<meta http-equiv="content-type" content="text/html; charset=utf-8" name="description" content="ISYMREG tree report"/>\n');
fprintf(fid,['<title>ISYMREG Trees. Config: ' char(isr.info.configFile) '. Trees from individual: ' dispId '</title>\n']);

fprintf(fid,'<link href=''http://fonts.googleapis.com/css?family=Open+Sans'' rel=''stylesheet'' type=''text/css''>');
fprintf(fid,'<link href=''http://fonts.googleapis.com/css?family=Roboto'' rel=''stylesheet'' type=''text/css''>');
fprintf(fid,'<link href=''http://fonts.googleapis.com/css?family=Oxygen'' rel=''stylesheet'' type=''text/css''>');
fprintf(fid,'<link href=''http://fonts.googleapis.com/css?family=PT+Sans'' rel=''stylesheet'' type=''text/css''>');

fprintf(fid,'<script type="text/javascript" src="http://www.google.com/jsapi"></script>\n');
fprintf(fid,'<script type="text/javascript">google.load(''visualization'', ''1'', {packages: [''orgchart'']});\n');
fprintf(fid,'</script>\n');

fprintf(fid,'<style>');
fprintf(fid,'.google-visualization-orgchart-node {');
fprintf(fid,['color: ' nodeTextColor ' ;']);
fprintf(fid,'text-align: center;');
fprintf(fid,'vertical-align: middle;');
fprintf(fid,['font-family: ''' font  ''',''Helvetica Neue'',helvetica,arial,sans-serif;']);
fprintf(fid,['border: ' nodeBorderStyle ' ;']);
fprintf(fid,['background-color: ' nodeColor1 ';']);
fprintf(fid,['background: -webkit-gradient(linear, left top, left bottom, from(' nodeColor1 '), to(' nodeColor2 '));']);
fprintf(fid,'vertical-align: middle;');

if ~boxShadow
    fprintf(fid,'box-shadow: none;');
    fprintf(fid,'-webkit-box-shadow: none;');
    fprintf(fid,'-moz-box-shadow: none;');
end

fprintf(fid,'}');
fprintf(fid,'h1, h2, h3 {\n');
fprintf(fid,'color: #0073bd; ');
fprintf(fid,'margin-top: 20px; ');
fprintf(fid,'\n}\n');
fprintf(fid,'</style>');

fprintf(fid,'<style>');
fprintf(fid,'.google-visualization-orgchart-lineleft {');
fprintf(fid,[' border-left: ' connectionLineStyle ' ; }']);
fprintf(fid,'.google-visualization-orgchart-lineright {');
fprintf(fid,[' border-right: ' connectionLineStyle ' ; }']);
fprintf(fid,'.google-visualization-orgchart-linebottom {');
fprintf(fid,[' border-bottom: ' connectionLineStyle ' ; }']);
fprintf(fid,'</style>');

isymreg_write_tree_chart_js(fid,isr,isr_model);

fprintf(fid,'</head>');

fprintf(fid,['<body style="font-family: ''' font ''',''Helvetica Neue'', helvetica, arial, sans-serif; ">']);
fprintf(fid,'<div style="text-align: left;margin-bottom: 30px; margin-top: 30px;margin-left: 30px;">');

fprintf(fid,'<h2>ISYMREG tree structure report</h2>');

if ~isempty(setname)
    fprintf(fid,['<p class="text">' setname '</p>\n']);
end

if isnumeric(ID) && ID > 0 && ID <= isr.runcontrol.pop_size
    fprintf(fid,['<p class="text">For individual with ID: ' int2str(ID) '</p>\n']);
elseif ischar(ID) && strcmpi(ID,'best')
    fprintf(fid,'<p class="text">For best model on training data.</p>\n');
elseif ischar(ID) && strcmpi(ID,'valbest')
    fprintf(fid,'<p class="text">For best model on validation data.</p>\n');
elseif ischar(ID) && strcmpi(ID,'testbest')
    fprintf(fid,'<p class="text">For best model on test data.</p>\n');
elseif isa(ID,'struct') && isfield(ID,'valid')
    fprintf(fid,'<p class="text">For a user generated model struct.</p>\n');
end
fprintf(fid,['<p class="date">' datestr(now) '</p>\n']);

for n=1:isr_model.genes.num_genes
    fprintf(fid,'<table>');
    fprintf(fid,'<tr>');
    fprintf(fid,'<td style="text-align:center;">');
    fprintf(fid,['<p>Tree ' int2str(n) '</p><p style="color:gray;"> nodes = ' int2str(isymreg_tree_node_count(isr_model.genes.geneStrs{n}))...
        ' depth = ' int2str(isymreg_tree_depth(isr_model.genes.geneStrs{n})) ' complexity = ' int2str(isymreg_tree_complexity(isr_model.genes.geneStrs{n}))   '</p>\n']);
    fprintf(fid,'</td>');
    fprintf(fid,'</tr>');
    fprintf(fid,'<tr>');
    fprintf(fid,'<td>');
    fprintf(fid,['<div id="tree' int2str(n) '" style="width: 300px;"></div>\n']);
    fprintf(fid,'</td>');
    fprintf(fid,'</tr>');
    fprintf(fid,'</table>');
    fprintf(fid,'<p></p>\n');
end

fprintf(fid,'</div>');

fprintf(fid,'<p>&nbsp;</p>\n');
fprintf(fid,'<p>&nbsp;</p>\n');
fprintf(fid,'<p style="color:gray;text-align:center;">ISYMREG - the symbolic data mining platform for MATLAB</p>');

fprintf(fid,'</body>\n');
fprintf(fid,'</html>\n');
fclose(fid);

disp(['Trees drawn to ' reportName '.htm']);
disp('Opening in system browser.');
web(htmlFileName,'-browser');
