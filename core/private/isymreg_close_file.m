function isymreg_close_file(file_id)

if ~isempty(fopen(file_id))
    fclose(file_id);
end

end
