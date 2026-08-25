function isr = isymreg_assign_adf(isr)
funNames = isr.nodes.adf.name;
funSymbols = isr.nodes.adf.eval;

for k=1:length(funNames)
   assignin('caller', funNames{k}, str2func(funSymbols{k}));
end

end
