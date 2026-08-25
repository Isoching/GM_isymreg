function c = isymreg_logic_or(a,b)
if any(isnan(a)) || any(isnan(b))
    c = nan;
    return;
end
c = double(or(real(a),real(b)));