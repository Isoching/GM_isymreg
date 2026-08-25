function isr = isymreg_finalize_active_learning(isr)

if ~isfield(isr,'active_learning') || ...
        ~isstruct(isr.active_learning) || ...
        ~isfield(isr.active_learning,'enable') || ...
        ~isr.active_learning.enable
    return;
end

settings = isr.active_learning;
candidate_inputs = settings.candidate_inputs;
options = rmfield(settings,{'enable','candidate_inputs'});
result = isymreg_select_active_samples(isr,candidate_inputs,options);
result.generated_after_selection = isfield(isr.results,'selection') && ...
    isr.results.selection.locked;
result.test_response_accessed = false;
isr.results.active_learning = result;

end
