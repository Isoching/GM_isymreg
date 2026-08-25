function [xdata,ydata,xdataref,ydataref] = isymreg_regression_error_curve(y,ypred)

err = abs(y - ypred);
m = numel(err);
eprev = 0;
correct = 0;

datapoints = 1;

errs= sort(err);

for i=1:m
    if errs(i) > eprev
        xdata(datapoints,1)= eprev;
        ydata(datapoints,1) = correct/m;
        datapoints = datapoints + 1;
        eprev = errs(i);
    end
    correct = correct + 1;
end

xdata(datapoints,1) = errs(m);
ydata(datapoints,1) = correct/m;

err = abs(y-mean(y));
errs= sort(err);
eprev = 0;
correct = 0;
datapoints = 1;

for i=1:m
    if errs(i) > eprev
        xdataref(datapoints,1) = eprev;
        ydataref(datapoints,1) = correct/m;
        datapoints = datapoints + 1;
        eprev = errs(i);
    end
    correct = correct + 1;
end

xdataref(datapoints,1) = errs(m);
ydataref(datapoints,1) = correct/m;