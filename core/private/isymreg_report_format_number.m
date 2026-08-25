function output = isymreg_report_format_number(value)

if isempty(value) || ~isscalar(value) || isnan(value)
    output = 'N/A';
elseif isinf(value)
    if value > 0
        output = '∞';
    else
        output = '−∞';
    end
elseif value == 0
    output = '0';
elseif abs(value) >= 10000 || abs(value) < 0.001
    output = sprintf('%.3e',value);
else
    output = sprintf('%.5g',value);
end

end

