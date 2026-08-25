function digest = isymreg_hash_bytes(value)

if ischar(value)
    bytes = unicode2native(value,'UTF-8');
elseif isstring(value) && isscalar(value)
    bytes = unicode2native(char(value),'UTF-8');
elseif isa(value,'uint8')
    bytes = value(:)';
else
    error('ISYMREG:InvalidHashInput','Hash input must be text or uint8 data.');
end

try
    engine = java.security.MessageDigest.getInstance('SHA-256');
    engine.update(bytes);
    raw_digest = typecast(engine.digest(),'uint8');
    digest = lower(reshape(dec2hex(raw_digest,2).',1,[]));
catch
    modulus = 4294967291;
    multipliers = [33 257 65599 131071 524287 999983 1000003 1048573];
    states = [5381 2166136261 314159265 271828183 161803399 141421357 173205081 223606797];
    numeric_bytes = double(bytes(:));
    for byte_index = 1:numel(numeric_bytes)
        states = mod(states .* multipliers + numeric_bytes(byte_index) + byte_index,modulus);
    end
    pieces = arrayfun(@(item) lower(dec2hex(uint32(item),8)),states,'UniformOutput',false);
    digest = strjoin(pieces,'');
end
