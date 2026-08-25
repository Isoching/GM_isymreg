function sample = isymreg_load_project_sample()

sample_file = fullfile(fileparts(mfilename('fullpath')),'isymreg_project_sample.mat');
if exist(sample_file,'file') ~= 2
    sample = isymreg_generate_project_sample(fileparts(sample_file));
    return;
end
loaded = load(sample_file,'sample');
sample = loaded.sample;
if ~isfield(sample,'schema_version') || sample.schema_version ~= 1
    error('ISYMREG:InvalidProjectSample','The project sample schema is not supported.');
end

end
