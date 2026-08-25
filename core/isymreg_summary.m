function isymreg_summary(isr,plotlog)

if nargin < 1
    disp('Usage is SUMMARY(ISYMREG) to plot log fitness values or SUMMARY(ISYMREG,FALSE) to plot raw fitness values.');
    return;
end

if nargin < 2 || isempty(plotlog)
    plotlog = true;
end

if isr.info.merged
    mergeStr = '1st run in merged population';
else
    mergeStr = 'run';
end

if ~isempty(isr.userdata.name)
    setname = ['. Data: ' isr.userdata.name];
else
    setname='';
end

if isymreg_is_regression_fitness(isr)
    ylab1 = 'Log RMSE';
    ylab2 = 'RMSE';
else
   ylab1 = ['Log ' isr.fitness.label];
   ylab2 = isr.fitness.label;
end

if any(isr.results.history.bestfitness <= 0)
    plotlog = false;
end

h = figure;
set(h,'name','ISYMREG run summary','numbertitle','off');

if ~plotlog && isymreg_is_regression_fitness(isr)
    ylab1 = 'RMSE';
end

if plotlog
    subplot(2,1,1);
    stairs(0:1:isr.state.count-1,log(isr.results.history.bestfitness),'LineWidth',2,'Color',[0 0.45 0.74]);
    ylabel(ylab1);
else
    subplot(2,1,1);
    stairs(0:1:isr.state.count-1,isr.results.history.bestfitness,'LineWidth',2,'Color',[0 0.45 0.74]);
    ylabel(ylab2);
end
a=axis;
a(2) = isr.state.count-1;axis(a);
grid on;

title({['Summary of ' mergeStr], ['Config: ' char(isr.info.configFile) setname '.']},'interpreter','none','fontWeight','bold');
xlabel('Generation');
legend('Best fitness');
legend boxoff;

subplot(2,1,2);
hold on;
plot(0:isr.state.count-1,isr.results.history.meanfitness,'-x','LineWidth',2,'Color',[0.85 0.33 0.1]);
plot(0:isr.state.count-1,isr.results.history.meanfitness+isr.results.history.std_devfitness,'r:');hold on;
plot(0:isr.state.count-1,isr.results.history.meanfitness-isr.results.history.std_devfitness,'r:');
a=axis;
a(2) = isr.state.count-1;axis(a);
set(gca,'box','on');
legend('Mean fitness (+ - 1 std. dev)');
legend boxoff;
xlabel('Generation');
ylabel(ylab2);
grid on;
hold off;
