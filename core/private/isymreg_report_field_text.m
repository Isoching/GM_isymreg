function value = isymreg_report_field_text(container,field,default_value)

if isfield(container,field) && ~isempty(container.(field))
    value = container.(field);
    if isstring(value) && isscalar(value)
        value = char(value);
    elseif isa(value,'function_handle')
        value = func2str(value);
    elseif ~ischar(value)
        value = default_value;
    end
else
    value = default_value;
end

end

