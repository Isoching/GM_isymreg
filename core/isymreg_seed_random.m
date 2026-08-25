function isr = isymreg_seed_random(isr,seed)

if nargin < 2 || isempty(seed)
    seed = floor(sum(100*clock));
end

if ~isnumeric(seed) || ~isscalar(seed) || ~isfinite(seed)
    error('ISYMREG:InvalidRandomSeed','The random seed must be a finite numeric scalar.');
end

seed = mod(floor(double(seed)),2^32);
isr.info.PRNGseed = seed;
rng(seed,'twister');
