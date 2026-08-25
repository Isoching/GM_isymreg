function export_files = isymreg_model_report(isr,selector,report_name,no_browser,report_data)

export_files = struct('available',false,'message','','items',struct('label',{},'file',{},'href',{}));

if nargin < 2
    disp('Usage: isymreg_model_report(isr,selector)');
    return;
end

if nargin < 3 || isempty(report_name)
    report_name = 'modelreport';
end

if nargin < 4 || isempty(no_browser)
    no_browser = false;
end

if nargin < 5 || isempty(report_data)
    report_data = struct;
end

if ~isstruct(report_data)
    error('ISYMREG:InvalidReportData','Optional report data must be supplied as a structure.');
end

if isstring(report_name) && isscalar(report_name)
    report_name = char(report_name);
end

if ~ischar(report_name)
    error('ISYMREG:InvalidReportName','The report name must be a character vector or string scalar.');
end

[html_file,display_name] = resolve_report_path(report_name);
output_folder = fileparts(html_file);
if ~isempty(output_folder) && exist(output_folder,'dir') ~= 7
    mkdir(output_folder);
end

[model,datasets,report,advanced] = isymreg_build_report_data(isr,selector,display_name,report_data);
export_files = isymreg_export_report_data(html_file,report,datasets,advanced,report_data);
advanced.exports = export_files;

fid = fopen(html_file,'w','n','UTF-8');
if fid == -1
    error('ISYMREG:ReportWriteFailed','Could not open %s for writing.',html_file);
end
cleanup = onCleanup(@() isymreg_close_file(fid));

disp('Generating offline visualisations ...');
isymreg_render_model_report(fid,isr,model,datasets,report,advanced);
fclose(fid);
clear cleanup

disp(['Model report created: ' html_file]);
if ~no_browser
    disp('Opening report in system browser.');
    web(html_file,'-browser');
end

end

function [html_file,display_name] = resolve_report_path(report_name)

[folder,base,extension] = fileparts(report_name);
if isempty(base)
    base = 'modelreport';
end
if isempty(extension)
    extension = '.htm';
elseif ~ismember(lower(extension),{'.htm','.html'})
    base = [base extension];
    extension = '.htm';
end
html_file = fullfile(folder,[base extension]);
display_name = strrep(base,'_',' ');

end
