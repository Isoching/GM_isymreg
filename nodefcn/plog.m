function out = plog(x)
out = log(abs(x));
out(~isfinite(out)) = 0;
