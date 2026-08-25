function x = pdiv(arg1,arg2)
x = arg1./arg2;
x(~isfinite(x)) = 0;
