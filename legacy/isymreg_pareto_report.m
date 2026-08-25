function varargout = isymreg_pareto_report(isr,reportName,nobrowser)

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if ~isymreg_is_regression_fitness(isr)
    error('isymreg_pareto_report supports multigene symbolic regression populations only.');
end

if nargin < 2 || isempty(reportName)
    reportName = 'pareto';
end

if nargin < 3 || isempty(nobrowser)
    nobrowser = false;
end

if ~ischar(reportName)
    error('The reportname parameter must be a string.');
end

htmlFileName = [reportName '.htm'];
fid = fopen(htmlFileName,'wt+');

if fid == -1
    error(['Could not open the file ' htmlFileName ' for writing.']);
end

f = isymreg_model_filter;
f.paretoFront = true;
f.minR2train = 0;
[isr_filtered,paretoInds] = f.applyFilter(isr);
paretoInds = find(paretoInds);

if nargout > 0
    varargout{1} = paretoInds;
end

if nargout == 2
     varargout{2} = isr_filtered;
end

popsize = numel(isr.pop);
frontSize = numel(isr_filtered.pop);

writeheader(isr_filtered,paretoInds,fid);

fprintf(fid,'<body>\n');
fprintf(fid,'<body style="font-family: ''Open Sans'',''Helvetica Neue'', Helvetica, Arial, sans-serif; border: 0;">\n');
fprintf(fid,'<div style="text-align: left; margin-bottom: 50px;margin-top: 50px;margin-left: 15px;">');
fprintf(fid,'<h2>ISYMREG pareto front report</h2>');
fprintf(fid,['<p>' datestr(now) '</p>\n']);

if ~isempty(isr.userdata.name)
    fprintf(fid,['<p>Data: ' isr.userdata.name '</p>\n']);
end
fprintf(fid,['<p>Config file: ' func2str(isr.info.configFile) '.m</p>\n']);
fprintf(fid,['<p>Number of models on front: ' int2str(frontSize) '</p>']);
fprintf(fid,['<p>Total models: ' int2str(popsize) '</p>']);

fprintf(fid,'<p style="margin-top: 30px;">This report shows the expressional complexity/performance characteristics (on training data) of symbolic models on the pareto front.</p>');
fprintf(fid,'<p>Numerical precision is reduced for display purposes.</p>');
fprintf(fid,'<p style="margin-bottom: 30px;">Click on column headers to sort models by expressional complexity and goodness of fit (R<sup>2</sup>).</p>');
fprintf(fid,'<div id="perf_table">');
fprintf(fid,'</div>\n');

fprintf(fid,'<p style="color:gray;text-align:center;margin-top: 50px;">ISYMREG - the symbolic data mining platform for MATLAB</p>');
fprintf(fid,'</div>\n');
fprintf(fid,'</body>\n');
fprintf(fid,'</html>\n');
fclose(fid);

disp(['Model report created in ' reportName '.htm']);

if ~nobrowser
    disp('Opening report in system browser.');
    web(htmlFileName,'-browser');
end

function writeheader(isr,paretoInds,fid)

fprintf(fid,'<!DOCTYPE html>\n');
fprintf(fid,'<html lang="en">\n');
fprintf(fid,'<head>\n');
fprintf(fid,'<meta http-equiv="content-type" content="text/html; charset=utf-8" name="description" content="ISYMREG Pareto report"/>\n');

setStr = '';
if ~isempty(isr.userdata.name)
    setStr = [' Data: ' isr.userdata.name];
end

fprintf(fid,['<title>ISYMREG pareto front report.' setStr '</title>\n']);
fprintf(fid,'<script type="text/javascript" src="http://www.google.com/jsapi"></script>\n');

fprintf(fid,'<script type="text/javascript">google.load(''visualization'', ''1'', {packages: [''table'']});\n');
fprintf(fid,'</script>\n');

fprintf(fid,'<link href=''http://fonts.googleapis.com/css?family=Open+Sans'' rel=''stylesheet'' type=''text/css''>');

reportStyles(fid);
generateTable(isr,paretoInds,fid);
fprintf(fid,'</head>\n');

function generateTable(isr,paretoInds,fid)

fprintf(fid,'<script type="text/javascript">\n');
fprintf(fid,'function drawPerformanceTable() {\n');
fprintf(fid,'var data = new google.visualization.DataTable();\n');
fprintf(fid,'data.addColumn(''number'',''Model ID'');\n');
fprintf(fid,'data.addColumn(''number'',''Goodness of fit (R<sup>2</sup>)'');\n');
fprintf(fid,'data.addColumn(''number'',''Model complexity'');\n');
fprintf(fid,'data.addColumn(''string'',''Model'');\n');

numModels = numel(isr.pop);

fprintf(fid,['data.addRows(' int2str(numModels) ');\n']);

for i = 1:numModels
    cellnum = int2str(i-1);
    model = isymreg_model_to_struct(isr,i,false,true,true,true);

    if model.valid
        eqn = isymreg_html_format( isymreg_html_equation(isr,char(vpa(model.sym,3)),3) );
    else
        eqn=['Invalid model (' model.invalidReason ')'];
    end

    fprintf(fid,['data.setCell(' cellnum ',0, '  int2str(paretoInds(i))  ');\n']);
    fprintf(fid,['data.setCell(' cellnum  ',1, '  num2str(model.train.r2,3)  ');\n']);
    fprintf(fid,['data.setCell(' cellnum ',2, ' int2str(model.expComplexity) ');\n']);
    fprintf(fid,['data.setCell(' cellnum ',3, ''' eqn ''');\n']);
end

fprintf(fid,'viz = new google.visualization.Table(document.getElementById(''perf_table''));\n');
fprintf(fid,'viz.draw(data,  {width: 1000, allowHtml: true});}\n');
fprintf(fid,'google.setOnLoadCallback(drawPerformanceTable);\n');
fprintf(fid,' </script>\n');

function reportStyles(fid)

fprintf(fid,'\n<style>\n');
fprintf(fid,'h1, h2, h3 {\n');
fprintf(fid,'color: #0073bd; ');
fprintf(fid,'margin-top: 20px; ');
fprintf(fid,'\n}\n');
fprintf(fid,'p.warn {\n');
fprintf(fid,'color: #993300; ');
fprintf(fid,'\n}\n');
fprintf(fid,'.google-visualization-table-table .google-visualization-table-td-number {\n');
fprintf(fid,'font-family: ''Open Sans'',''Helvetica Neue'', Helvetica, Arial, sans-serif;');
fprintf(fid,'text-align: left;');
fprintf(fid,'\n}\n');
fprintf(fid,'.google-visualization-table-td {\n');
fprintf(fid,'padding-top: 6px;');
fprintf(fid,'padding-bottom: 6px;');
fprintf(fid,'font-size: 14px;');
fprintf(fid,'\n}\n');
fprintf(fid,'</style>\n');
