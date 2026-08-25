function [isr,discard,discard_count] = isymreg_check_evolution_rules( ...
    isr,offspring,discard_count)

discard = false;

if ~isr.evolution.rules.use || ...
        discard_count >= isr.evolution.rules.attempts
    return;
end

offspring_index = 1;

while offspring_index <= numel(offspring) && ~discard
    individual = offspring{offspring_index};

    for rule_index = 1:numel(isr.evolution.rules.sets)
        rule = isr.evolution.rules.sets{rule_index};
        rule_function = rule{1};
        rule_parameter = rule{2};

        for gene_index = 1:numel(individual)
            expression = individual{gene_index};
            [isr,fit] = rule_function(isr,expression,rule_parameter);

            if isr.evolution.rules.strict && fit < 1.0
                discard = true;
                discard_count = discard_count + 1;
            end
        end
    end

    offspring_index = offspring_index + 1;
end

if discard
    isr.evolution.rules.discards = isr.evolution.rules.discards + 1;
end
