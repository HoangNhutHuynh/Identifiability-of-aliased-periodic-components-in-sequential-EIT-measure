function kt_write_struct(file, R)
%KT_WRITE_STRUCT Write a struct array to CSV, one row per element (numbers with 17 digits).
%
% Author: Hoang Nhut Huynh

f = fieldnames(R);
fid = fopen(file, 'w');
fprintf(fid, '%s\n', strjoin(f.', ','));
for i = 1:numel(R)
    v = cellfun(@(k) cell2(R(i).(k)), f, 'UniformOutput', false);
    fprintf(fid, '%s\n', strjoin(v.', ','));
end
fclose(fid);
end

function s = cell2(x)
if ischar(x), s = ['"' strrep(x, '"', '""') '"']; else, s = sprintf('%.17g', x); end
end
