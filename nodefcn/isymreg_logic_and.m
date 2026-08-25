function c = isymreg_logic_and(a,b)
if any(isnan(a)) || any(isnan(b))
    c = nan;
    return;
end
c = double(and(real(a),real(b)));