function isr = isymreg_initialize_parallel(isr)

isr.runcontrol.parallel.ok = false;
automatic_mode = isr.runcontrol.parallel.auto;
toolbox_available = isr.info.toolbox.parallel();

if automatic_mode && ~toolbox_available
    isr.runcontrol.parallel.enable = false;
    return
end

if automatic_mode
    isr.runcontrol.parallel.enable = true;
    isr.runcontrol.parallel.autosize = true;
end

if ~isr.runcontrol.parallel.enable
    return
end

if ~toolbox_available
    error('ISYMREG:ParallelUnavailable', ...
        'Parallel evaluation was requested, but Parallel Computing Toolbox is unavailable.');
end

existing_pool = gcp('nocreate');

if isr.runcontrol.parallel.autosize
    requested_workers = [];
    pool_is_usable = ~isempty(existing_pool) && existing_pool.Connected;
else
    requested_workers = isr.runcontrol.parallel.numWorkers;
    if ~isscalar(requested_workers) || requested_workers < 1 || mod(requested_workers,1)
        error('ISYMREG:InvalidWorkerCount','The requested parallel worker count must be a positive integer.');
    end
    pool_is_usable = ~isempty(existing_pool) && existing_pool.Connected && ...
        existing_pool.NumWorkers == requested_workers;
end

if pool_is_usable
    isr.runcontrol.parallel.numWorkers = existing_pool.NumWorkers;
    isr.runcontrol.parallel.ok = true;
    display_pool_status(isr);
    return
end

if ~isempty(existing_pool)
    delete(existing_pool);
end

try
    if isempty(requested_workers)
        active_pool = parpool;
    else
        active_pool = parpool(requested_workers);
    end
    isr.runcontrol.parallel.numWorkers = active_pool.NumWorkers;
    isr.runcontrol.parallel.ok = true;
    display_pool_status(isr);
catch exception
    isr.runcontrol.parallel.ok = false;
    isr.runcontrol.parallel.enable = false;
    if automatic_mode
        if ~isr.runcontrol.quiet
            warning('ISYMREG:ParallelFallback', ...
                'Parallel pool startup failed; continuing in serial mode: %s',exception.message);
        end
    else
        error('ISYMREG:ParallelStartupFailed', ...
            'Unable to start the requested parallel pool: %s',exception.message);
    end
end

function display_pool_status(isr)

if ~isr.runcontrol.quiet
    disp(' ');
    disp(['ISYMREG: parallel evaluation enabled with ' ...
        num2str(isr.runcontrol.parallel.numWorkers) ' workers.']);
    disp(' ');
end
