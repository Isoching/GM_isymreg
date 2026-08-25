function isr = eH2O_PTJ_V(isr,profile)

if nargin < 2
    profile = 'production';
end
isr = isymreg_electrolysis_sample_config(isr,'eH2O_PTJ_V',profile);
