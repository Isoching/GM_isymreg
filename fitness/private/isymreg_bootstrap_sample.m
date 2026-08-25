function indices = isymreg_bootstrap_sample(data,sample_size)

row_count = size(data,1);
indices = randi(row_count,sample_size,1);
