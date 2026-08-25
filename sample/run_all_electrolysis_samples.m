function results = run_all_electrolysis_samples(profile,base_seed)
%RUN_ALL_ELECTROLYSIS_SAMPLES Run the six target-specific sample models.

if nargin < 1 || isempty(profile)
    profile = 'smoke';
end
if nargin < 2 || isempty(base_seed)
    base_seed = 42;
end

catalog = isymreg_electrolysis_sample_catalog();
template = struct('id','','seed',[],'isr',[],'test_audit',[]);
results = repmat(template,numel(catalog),1);

for sample_index = 1:numel(catalog)
    sample_id = catalog(sample_index).id;
    sample_seed = base_seed + sample_index - 1;
    configuration = @(isr) isymreg_electrolysis_sample_config( ...
        isr,sample_id,profile);
    fprintf('Running %s (%s profile, seed %d)\n', ...
        sample_id,char(profile),sample_seed);
    isr = isymreg_run(configuration,sample_seed);
    results(sample_index).id = sample_id;
    results(sample_index).seed = sample_seed;
    results(sample_index).isr = isr;
    results(sample_index).test_audit = isymreg_get_test_audit(isr);
end

end
