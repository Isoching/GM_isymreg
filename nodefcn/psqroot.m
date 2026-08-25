function y = psqroot(x)
y = sqrt(abs(x));
y(~isfinite(y)) = 0;
