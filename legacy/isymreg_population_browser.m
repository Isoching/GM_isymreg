function isymreg_population_browser(isr,dataset,ID,complexityType,logR2)

if nargin < 1
    disp('Basic usage is POPBROWSER(ISYMREG)');
    return;
end

if nargin < 2 || isempty(dataset)
    dataset = 'train';
end

if nargin < 3
    ID = [];
end

if nargin < 4 || isempty(complexityType)
    complexityType = 1;
end

if nargin < 5 || isempty(logR2)
    logR2 = false;
end

if ischar(complexityType) || ischar(logR2)
    error('complexityType and logR2 parameters must not be strings.');
end

if complexityType < 0 || complexityType > 1
    error('Complexity type must be 0 = node count or 1 = expressional.');
end

if isr.runcontrol.pop_size > 750
    disp('Please wait, performing Pareto sort of population ...');
end

browserFig = figure('visible','off'); set(browserFig,'name','ISYMREG Population browser');
ax1 = gca; set(ax1 ,'box','on')

if ~isempty(isr.userdata.name)
    setname = ['Data: ' isr.userdata.name];
else
    setname = '';
end

mergeStr = '';
if isr.info.merged && isr.info.filtered
    mergeStr = ' (merged & filtered)';
elseif isr.info.merged
    mergeStr = ' (merged)';
elseif isr.info.filtered
    mergeStr = ' (filtered)';
end

mgmodel = false;
if isymreg_is_regression_fitness(isr)

    mgmodel = true;

    if strcmpi(dataset,'train')

        yvals = 1 - isr.fitness.r2train;
        ylabelContent = '1-R^2 (training)';
        yvalBest = 1 - isr.results.best.r2train;

    elseif strcmpi(dataset,'val')

        if isfield(isr.fitness,'r2val')
            yvals = 1 - isr.fitness.r2val;
            ylabelContent = '1-R^2 (validation)';
            yvalBest = 1 - isr.results.best.r2val;
        else
            error('No validation data was found.');
        end

    elseif strcmpi(dataset,'test')

        if isfield(isr.fitness,'r2test')
            yvals = 1 - isr.fitness.r2test;
            ylabelContent = '1-R^2 (testing)';
            yvalBest = 1 - isr.results.best.r2test;
        else
            error('No test data was found.');
        end
    else
        error('The specified data set must be ''train'',''val'' or ''test''.');
    end

    if complexityType
        bluedots = plot(ax1,isr.fitness.complexity,yvals,'o');
    else
        bluedots = plot(ax1,isr.fitness.nodecount,yvals,'o');
    end

    set(bluedots,'markeredgecolor','none','markerfacecolor',[0 0.45 0.74]);
    hold on;

    if ~isempty(ID)

        if isa(ID,'struct')

            if  ~(isfield(ID,'expComplexity') && isfield(ID,'numNodes') )
                close(browserFig);
                error('Invalid multigene regression model structure supplied as ID');
            end

        elseif isnumeric(ID) && numel(ID) == 1

            if ID > isr.runcontrol.pop_size || ID  < 1
                close(browserFig);
                error('Supplied population index is invalid.');
            end

            ID = isymreg_model_to_struct(isr,ID,false,false,true);

        elseif ischar(ID) && strcmpi(ID,'best')

            ID = isymreg_model_to_struct(isr,'best',false,false,true);

        elseif ischar(ID) && strcmpi(ID,'valbest')

            ID = isymreg_model_to_struct(isr,'valbest',false,false,true);

            if ~ID.valid
                error('No validation data was found.');
            end

        elseif ischar(ID) && strcmpi(ID,'testbest')

            ID = isymreg_model_to_struct(isr,'testbest',false,false,true);

            if ~ID.valid
                error('No test data was found.');
            end

        else
            close(browserFig);
            error('Invalid model identifier supplied.');
        end

    end

    if complexityType
        xrank = isymreg_pareto_rank_one([yvals isr.fitness.complexity]);
        greendots = plot(ax1,isr.fitness.complexity(xrank==1),yvals(xrank==1),'o');
    else
        xrank = isymreg_pareto_rank_one([yvals isr.fitness.nodecount]);
        greendots = plot(ax1,isr.fitness.nodecount(xrank==1),yvals(xrank==1),'o');
    end

    set(greendots,'markerfacecolor','green','markeredgecolor',[0.25 0.25 0.25]);
    isr.fitness.values = yvals;

    if ~isempty(ID)
        plotmodeldot = true;

        if strcmpi(dataset,'train') && ~ID.train.warning
            modeldotYval = 1 - ID.train.r2;
        elseif strcmpi(dataset,'val') && ~ID.val.warning
            modeldotYval = 1 - ID.val.r2;
        elseif strcmpi(dataset,'test') && ~ID.test.warning
            modeldotYval = 1 - ID.test.r2;
        else
            plotmodeldot = false;
        end

        if plotmodeldot
            if complexityType
                modeldot = plot(ax1,ID.expComplexity,modeldotYval,'mo','linewidth',1,'markersize',8);
            else
                modeldot = plot(ax1,ID.numNodes,modeldotYval,'mo','linewidth',1,'markersize',8);
            end
            set(modeldot,'markerfacecolor','magenta','markeredgecolor','black');
        end
    end

    if complexityType
        bestComplexity = isr.results.best.complexity;
    else
        bestComplexity = isr.results.best.nodecount;
    end

    plot(ax1,bestComplexity,yvalBest,'ro','linewidth',2,'markersize',8);
    grid on; ylabel(ax1,ylabelContent);

    set(ax1,'Ylim',[0 1]);

    if complexityType
        xlabel(ax1,'Expressional complexity');
    else
        xlabel(ax1,'Number of nodes');
    end
    hold off;

    title(ax1,{['Population' mergeStr ' models = ' num2str(isr.runcontrol.pop_size)],...
        setname},'interpreter','none','FontWeight','bold');

    if logR2
        set(ax1,'Yscale','log');
        set(ax1,'Ylimmode','auto');
    end

else
    if complexityType
        bluedots = plot(ax1,isr.fitness.complexity,isr.fitness.values,'o');
    else
        bluedots = plot(ax1,isr.fitness.nodecount,isr.fitness.values,'o');
    end

    set(bluedots,'markeredgecolor','none','markerfacecolor',[0 0.45 0.74]);
    hold on; grid on;

    best_fit = isr.results.best.fitness;
    if complexityType
        bestComplexity = isr.results.best.complexity;
    else
        bestComplexity = isr.results.best.nodecount;
    end

    plot(ax1,bestComplexity,best_fit,'ro','linewidth',2,'markersize',8);
    ylabel(ax1,isr.fitness.label);

    if complexityType
        xlabel(ax1,'Expressional complexity');
    else
        xlabel(ax1,'Number of nodes');
    end

    if isr.fitness.minimisation
        mo = 1;
    else
        mo = -1;
    end
    if complexityType
        xrank = isymreg_pareto_rank_one([(mo * isr.fitness.values) isr.fitness.complexity]);
        greendots = plot(ax1,isr.fitness.complexity(xrank == 1),isr.fitness.values(xrank == 1),'o');
    else
        xrank = isymreg_pareto_rank_one([(mo * isr.fitness.values) isr.fitness.nodecount]);
        greendots = plot(ax1,isr.fitness.nodecount(xrank == 1),isr.fitness.values(xrank == 1),'o');
    end

    set(greendots,'markerfacecolor','green','markeredgecolor',[0.25 0.25 0.25]);
    hold off;
    title(ax1,{['Population = ' mergeStr num2str(isr.runcontrol.pop_size)],...
        setname},'interpreter','none','FontWeight','bold');
end

isr.complexityType = complexityType;
grid on; set(browserFig,'userdata',isr); set(browserFig,'numbertitle','off'); set(browserFig,'visible','on');

dcManager = datacursormode(gcf);
if mgmodel && isr.info.toolbox.symbolic()
    set(dcManager,'UpdateFcn',@disp_mgmodel);
else
    set(dcManager,'UpdateFcn',@disp_indiv);
end

set(dcManager,'SnapToDataVertex','on');
set(dcManager,'enable','on');
drawnow;

function txt = disp_indiv(~,event_obj)

if verLessThan('Matlab','8.4')
    isr = get(gcbf,'userdata');
else
    isr = get(gcf,'userdata');
end

a = get(event_obj);
b = get(a.Target);

if strcmp(b.Type,'line')
    comp = a.Position(1);
    fitness = a.Position(2);

    fitInd = find(isr.fitness.values==fitness);

    if isr.complexityType
        compInd = find(isr.fitness.complexity==comp);
    else
        compInd = find(isr.fitness.nodecount==comp);
    end

    ind = intersect(fitInd,compInd);
    numInds = numel(ind);

    txt = cell(numInds+1,1);
    txt{1} ='Individual ID: ';
    for i=1:numInds
        txt{i+1} = int2str(ind(i));
    end
else
    txt = '';
end

function txt = disp_mgmodel(~,event_obj)

if verLessThan('Matlab','8.4')
    isr = get(gcbf,'userdata');
else
    isr = get(gcf,'userdata');
end

a = get(event_obj);
b = get(a.Target);

if strcmp(b.Type,'line')
    complexity = a.Position(1);
    fitness = a.Position(2);

    fitInd = find(isr.fitness.values==fitness);

    if isr.complexityType
        compInd = find(isr.fitness.complexity==complexity);
    else
        compInd = find(isr.fitness.nodecount==complexity);
    end

    ind = intersect(fitInd,compInd);
    numInds = numel(ind);

    if numInds > 0

        if numInds > 10
            disp('Multiple matching models: only displaying first 5.');
            ind = ind(1:5);
            numInds = 5;
        end

        txt = cell(numInds+1,2);
        txt{1,1} ='Individual ID: ';
        txt{1,2} ='Model: ';

        for i=1:numInds
            txt{i+1,1} = int2str(ind(i));
            try
                txt{i+1,2} = char(vpa(isymreg_model_to_symbolic(isr,ind(i),true),2));
            catch
                txt{i+1,2} = 'Invalid model';
            end
        end

    else
        txt = {'Model not found in population.'};
    end

else
    txt = '';
end
