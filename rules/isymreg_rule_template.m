function [isr_out, fit] = isymreg_rule_template(isr, expr, params)

params;

isr_out = isr;
fit = 1.0;
if isempty(expr)
    fit = 0.0;
end

end
