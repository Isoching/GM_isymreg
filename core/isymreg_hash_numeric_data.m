function digest = isymreg_hash_numeric_data(data)

shape = size(data);
header = [class(data) '|' sprintf('%d,',shape) '|' sprintf('%d',issparse(data)) '|' ...
    sprintf('%d',nnz(data)) '|'];
header_bytes = unicode2native(header,'UTF-8');

if issparse(data)
    [row_index,column_index,values] = find(data);
    row_bytes = typecast(uint64(row_index(:)),'uint8');
    column_bytes = typecast(uint64(column_index(:)),'uint8');
    value_bytes = numeric_bytes(values);
    bytes = [header_bytes(:);row_bytes(:);column_bytes(:);value_bytes(:)];
else
    value_bytes = numeric_bytes(data(:));
    bytes = [header_bytes(:);value_bytes(:)];
end

digest = isymreg_hash_bytes(uint8(bytes));

end

function bytes = numeric_bytes(values)

switch class(values)
    case 'double'
        bytes = typecast(values,'uint8');
    case 'single'
        bytes = typecast(values,'uint8');
    case 'int8'
        bytes = typecast(values,'uint8');
    case 'uint8'
        bytes = values;
    case 'int16'
        bytes = typecast(values,'uint8');
    case 'uint16'
        bytes = typecast(values,'uint8');
    case 'int32'
        bytes = typecast(values,'uint8');
    case 'uint32'
        bytes = typecast(values,'uint8');
    case 'int64'
        bytes = typecast(values,'uint8');
    case 'uint64'
        bytes = typecast(values,'uint8');
    otherwise
        error('ISYMREG:UnsupportedNumericClass','Unsupported numeric class %s.',class(values));
end

end
