function [value,found,stats] = isymreg_evaluation_cache(action,key,value,max_bytes)

persistent entries total_bytes clock hits misses evictions

if isempty(entries)
    entries = containers.Map('KeyType','char','ValueType','any');
    total_bytes = 0;
    clock = uint64(0);
    hits = uint64(0);
    misses = uint64(0);
    evictions = uint64(0);
end

if nargin < 4 || isempty(max_bytes)
    max_bytes = 256 * 1024 * 1024;
end

found = false;

while entries.Count > 0 && total_bytes > max_bytes
    all_keys = entries.keys;
    oldest_key = all_keys{1};
    oldest_entry = entries(oldest_key);
    for key_index = 2:numel(all_keys)
        candidate = entries(all_keys{key_index});
        if candidate.last_used < oldest_entry.last_used
            oldest_key = all_keys{key_index};
            oldest_entry = candidate;
        end
    end
    total_bytes = total_bytes - oldest_entry.bytes;
    remove(entries,oldest_key);
    evictions = evictions + 1;
end

switch lower(action)
    case 'get'
        if entries.isKey(key)
            clock = clock + 1;
            entry = entries(key);
            entry.last_used = clock;
            entries(key) = entry;
            value = entry.value;
            found = true;
            hits = hits + 1;
        else
            value = [];
            misses = misses + 1;
        end
    case 'put'
        entry.value = value;
        measured = whos('entry');
        entry.bytes = measured.bytes;
        clock = clock + 1;
        entry.last_used = clock;
        if entries.isKey(key)
            previous = entries(key);
            total_bytes = total_bytes - previous.bytes;
            remove(entries,key);
        end
        if entry.bytes <= max_bytes
            while entries.Count > 0 && total_bytes + entry.bytes > max_bytes
                all_keys = entries.keys;
                oldest_key = all_keys{1};
                oldest_entry = entries(oldest_key);
                for key_index = 2:numel(all_keys)
                    candidate = entries(all_keys{key_index});
                    if candidate.last_used < oldest_entry.last_used
                        oldest_key = all_keys{key_index};
                        oldest_entry = candidate;
                    end
                end
                total_bytes = total_bytes - oldest_entry.bytes;
                remove(entries,oldest_key);
                evictions = evictions + 1;
            end
            entries(key) = entry;
            total_bytes = total_bytes + entry.bytes;
            found = true;
        end
    case 'reset'
        entries = containers.Map('KeyType','char','ValueType','any');
        total_bytes = 0;
        clock = uint64(0);
        hits = uint64(0);
        misses = uint64(0);
        evictions = uint64(0);
        value = [];
    case 'stats'
        value = [];
    otherwise
        error('ISYMREG:InvalidCacheAction','Unknown evaluation cache action %s.',action);
end

stats = struct('entries',entries.Count,'bytes',total_bytes, ...
    'hits',double(hits),'misses',double(misses),'evictions',double(evictions));
