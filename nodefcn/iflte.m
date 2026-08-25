function x = iflte(a,b,c,d)
x = ((a<=b) .* c) + ((a>b) .* d);
