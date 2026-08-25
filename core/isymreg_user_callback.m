function isr = isymreg_user_callback(isr)

if ~isempty(isr.userdata.user_fcn)
    [~,isr] = feval(isr.userdata.user_fcn,isr);
end
