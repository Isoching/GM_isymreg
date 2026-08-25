function x = thresh(a,b)
x=((a>=b) .* 1) + ((b>a) .* 0);
