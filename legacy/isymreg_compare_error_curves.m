function isymreg_compare_error_curves(isr,modelList,dataset,showBest,showValBest,showTestBest)
if nargin < 5 || isempty(showValBest)
    showValBest = false;
end

if nargin < 4 || isempty(showBest)
    showBest = false;
end

if nargin < 6 || isempty(showTestBest)
   showTestBest = false;
end

if nargin < 3
    dataset = 'train';
end

if nargin < 2 || isempty(modelList)
    disp('Usage is COMPAREMODELSREC(ISYMREG,MODELLIST)');
    return;
end

if ~isymreg_is_regression_fitness(isr)
    error('This function is only for use on multigene regression models.');
end

if isempty(dataset)
    dataset = 'train';
end

if strcmpi(dataset,'train')
    dset = 1;

elseif strcmpi(dataset,'test')

    require_test_audit(isr,'selected');
    dset = 2;

elseif strcmpi(dataset,'val')

    if ~isfield(isr.userdata,'xval')
        error('There is no validation data.');
    end
    dset = 3;

else
    error('The dataset must be ''train'', ''test'' or ''val''.');
end

if ~isnumeric(modelList) || size(modelList,1) > 1
    error('Supplied model list must be a row vector of model indices.');
end

numModels = numel(modelList);

if numModels > 5
    error('Maximum number of models to compare is 5.');
end

plotdata = struct;

for i=1:numModels
    if dset == 2
        [xdata,ydata,xref,yref] = test_error_curve(isr,modelList(i));
    else
        model = isymreg_model_to_struct(isr,modelList(i),false,false,false);
        if ~model.valid
            error(['Model ' num2str(modelList(i)) ' in the supplied list is invalid because: ' model.invalidReason]);
        end
    end
    if dset == 1
        [xdata,ydata,xref,yref] = isymreg_regression_error_curve(isr.userdata.ytrain,model.train.ypred);
    elseif dset == 3
        [xdata,ydata,xref,yref] = isymreg_regression_error_curve(isr.userdata.yval,model.val.ypred);
    end

    plotdata.xref = xref;
    plotdata.yref = yref;
    plotdata.model(i).xdata = xdata;
    plotdata.model(i).ydata = ydata;
end

pcol = 'bgrcy';
recFig = figure('visible','off','name','ISYMREG - REC model comparison','numbertitle','off');

plot(plotdata.model(1).xdata,plotdata.model(1).ydata,'b','LineWidth',2);
hold on;
legstr = cell(0);
legstr{1} = ['Model ID: ' num2str(modelList(1))];

pre2014b = verLessThan('matlab','8.4');

for i=2:numModels
    if pre2014b
        plot(plotdata.model(i).xdata,plotdata.model(i).ydata,'LineWidth',2,'Color',pcol(i));
    else
        plot(plotdata.model(i).xdata,plotdata.model(i).ydata,'LineWidth',2);
    end
    legstr{i} = ['Model ID: ' num2str(modelList(i))];
end

xlabel('Absolute error');
ylabel('Accuracy');
grid on;

if ~isempty(isr.userdata.name)
    dstr = [' Data set: ' isr.userdata.name];
else
    dstr = '';
end

if dset == 1
    title(['REC model comparison. Training data.' dstr],'interpreter','none','fontWeight','bold');
elseif dset == 2
    title(['REC model comparison. Test data.' dstr],'interpreter','none','fontWeight','bold');
else
    title(['REC model comparison. Validation data.' dstr],'interpreter','none','fontWeight','bold');
end

if showBest
    if dset == 2
        [xdata,ydata] = test_error_curve(isr,'best');
    else
        model = isymreg_model_to_struct(isr,'best');
    end
    if dset == 1
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.ytrain,model.train.ypred);
    elseif dset == 3
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.yval,model.val.ypred);
    end

    plot(xdata,ydata,'k','LineWidth',2);
    legstr = horzcat(legstr,'''Best'' model');
end

if showValBest && isfield(isr.userdata,'xval') && ~isempty(isr.userdata.xval)
    if dset == 2
        [xdata,ydata] = test_error_curve(isr,'valbest');
    else
        model = isymreg_model_to_struct(isr,'valbest');
    end
    if dset == 1
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.ytrain,model.train.ypred);
    elseif dset == 3
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.yval,model.val.ypred);
    end

    plot(xdata,ydata,'m','LineWidth',2);
    legstr = horzcat(legstr,'''Valbest'' model');
end

if showTestBest
    if dset == 2
        [xdata,ydata] = test_error_curve(isr,'testbest');
    else
        model = isymreg_model_to_struct(isr,'testbest');
    end
    if dset == 1
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.ytrain,model.train.ypred);
    elseif dset == 3
        [xdata,ydata] = isymreg_regression_error_curve(isr.userdata.yval,model.val.ypred);
    end

    plot(xdata,ydata,'g','LineWidth',2);
    legstr = horzcat(legstr,'''Testbest'' model');
end

legend(legstr);legend boxoff;
hold off;
set(recFig,'visible','on');

end

function audit = require_test_audit(isr,selector)

audit = isymreg_get_test_audit(isr,selector);
if ~audit.available || ~isfield(audit,'response') || ...
        ~isfield(audit,'prediction') || isempty(audit.response) || ...
        isempty(audit.prediction) || ...
        ~isequal(size(audit.response),size(audit.prediction)) || ...
        any(~isfinite(audit.response(:))) || ...
        any(~isfinite(audit.prediction(:))) || ...
        ~isreal(audit.response) || ~isreal(audit.prediction)
    error('ISYMREG:UnavailableTestAudit', ...
        'A complete signature-matched selected-model test audit is required.');
end

end

function [xdata,ydata,xref,yref] = test_error_curve(isr,selector)

audit = require_test_audit(isr,selector);
[xdata,ydata,xref,yref] = ...
    isymreg_regression_error_curve(audit.response,audit.prediction);

end
