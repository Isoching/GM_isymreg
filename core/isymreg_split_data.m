function split = isymreg_split_data(data,ratios,seed)

if nargin < 2 || isempty(ratios)
    ratios = [0.7 0.15 0.15];
end

if nargin < 3 || isempty(seed)
    seed = 42;
end

validateattributes(data,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(ratios,{'numeric'},{'vector','numel',3,'real','finite','nonnegative'});

ratios = double(ratios(:)');
if abs(sum(ratios) - 1) > 1e-12
    error('ISYMREG:InvalidSplitRatios','The training, validation, and test ratios must sum to one.');
end

sample_count = size(data,1);
required_partitions = nnz(ratios > 0);
if sample_count < required_partitions
    error('ISYMREG:InsufficientSplitData','The dataset is too small for the requested nonempty partitions.');
end

counts = floor(sample_count * ratios);
counts(ratios > 0 & counts == 0) = 1;

while sum(counts) > sample_count
    candidates = find(counts > 1);
    if isempty(candidates)
        error('ISYMREG:InvalidSplitCounts','Unable to construct the requested data partitions.');
    end
    [~,position] = max(counts(candidates) - sample_count * ratios(candidates));
    counts(candidates(position)) = counts(candidates(position)) - 1;
end

while sum(counts) < sample_count
    deficits = sample_count * ratios - counts;
    deficits(ratios == 0) = -Inf;
    [~,position] = max(deficits);
    counts(position) = counts(position) + 1;
end

random_state = rng;
restore_random_state = onCleanup(@() rng(random_state));
rng(seed,'twister');
order = randperm(sample_count);

train_end = counts(1);
validation_end = train_end + counts(2);
split.indices.train = order(1:train_end);
split.indices.validation = order(train_end + 1:validation_end);
split.indices.test = order(validation_end + 1:end);
split.train = data(split.indices.train,:);
split.validation = data(split.indices.validation,:);
split.test = data(split.indices.test,:);
split.ratios = ratios;
split.seed = seed;
clear restore_random_state
