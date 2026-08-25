function [value,found] = isymreg_ast_cache(action,key,value,max_entries)

persistent entries insertion_order

if isempty(entries)
    entries = containers.Map('KeyType','char','ValueType','any');
    insertion_order = {};
end

if nargin < 4 || isempty(max_entries)
    max_entries = 10000;
end

found = false;

while entries.Count > max_entries
    remove_key = insertion_order{1};
    insertion_order(1) = [];
    if entries.isKey(remove_key)
        remove(entries,remove_key);
    end
end

switch lower(action)
    case 'get'
        if entries.isKey(key)
            value = entries(key);
            found = true;
        else
            value = [];
        end
    case 'put'
        if ~entries.isKey(key)
            insertion_order{end+1} = key;
        end
        entries(key) = value;
        while entries.Count > max_entries
            remove_key = insertion_order{1};
            insertion_order(1) = [];
            if entries.isKey(remove_key)
                remove(entries,remove_key);
            end
        end
        found = true;
    case 'reset'
        entries = containers.Map('KeyType','char','ValueType','any');
        insertion_order = {};
        value = [];
    otherwise
        error('ISYMREG:InvalidCacheAction','Unknown AST cache action %s.',action);
end
