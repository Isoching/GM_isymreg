function [isr_out, fit] = isymreg_rule_no_nested_adfs(isr, expr, params)

isr_out = isr;

params;

adfs = isr.nodes.adf.seed_str;

adf_found = false;
open_count = 0;
k = 1;
fit = 1.0;

while k <= length(expr)

    if ~isempty(strfind(adfs, expr(k)))
        if adf_found
            fit = 0.0;
            break;
        else
            adf_found = true;
            k = k + 1;
        end
    end

    if strcmpi(expr(k), '(') && adf_found
        open_count = open_count + 1;
    end

    if strcmpi(expr(k), ')') && adf_found
        open_count = open_count - 1;
        if open_count == 0
            adf_found = false;
        end
    end

    k = k + 1;

end

end
