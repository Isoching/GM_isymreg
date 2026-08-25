function value = isymreg_report_numeric_field_value(container,field,default_value)

if isfield(container,field) && isnumeric(container.(field)) && isscalar(container.(field))
    value = container.(field);
else
    value = default_value;
end

end

