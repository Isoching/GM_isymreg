function b = isymreg_logic_not(a)
if any(isnan(a))
    b = nan;
    return;
end

b = double(not(real(a)));