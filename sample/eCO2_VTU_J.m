function isr = eCO2_VTU_J(isr,profile)

if nargin < 2
    profile = 'production';
end
isr = isymreg_electrolysis_sample_config(isr,'eCO2_VTU_J',profile);
