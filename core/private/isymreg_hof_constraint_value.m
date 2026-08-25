function [value,component,limit] = ...
        isymreg_hof_constraint_value(isr,base_value,complexity)

value = normalize_base_value(base_value);
component = 0;
limit = current_complexity_limit(isr);
if isfinite(limit)
    excess = max(0,double(complexity)-limit);
    scale = isr.selection.environmental.complexity_violation_scale;
    component = scale*(excess/max(1,limit));
    value = value+component;
end

end

function value = normalize_base_value(input)

value = Inf;
if isnumeric(input) && isscalar(input) && isreal(input) && ...
        isfinite(input) && input >= 0
    value = double(input);
end

end

function value = current_complexity_limit(isr)

value = Inf;
if ~isfield(isr,'evolution') || ...
        ~isfield(isr.evolution,'complexity_control') || ...
        ~isr.evolution.complexity_control.enable
    return;
end
settings = isr.evolution.complexity_control;
if isfield(isr,'state') && isfield(isr.state,'complexity_control') && ...
        isstruct(isr.state.complexity_control) && ...
        isfield(isr.state.complexity_control,'soft_limit') && ...
        isnumeric(isr.state.complexity_control.soft_limit) && ...
        isscalar(isr.state.complexity_control.soft_limit) && ...
        isreal(isr.state.complexity_control.soft_limit) && ...
        ~isnan(isr.state.complexity_control.soft_limit)
    value = double(isr.state.complexity_control.soft_limit);
elseif ~isempty(settings.initial_limit)
    value = double(settings.initial_limit);
end

end
