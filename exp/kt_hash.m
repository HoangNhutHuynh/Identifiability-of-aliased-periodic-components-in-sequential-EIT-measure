function h = kt_hash(x)
%KT_HASH SHA-256 (lower-case hex) of the IEEE doubles of a real or complex array.
%   h = kt_hash(x)   bytes hashed: real parts, then imaginary parts, column-major.
%   A uint8 input is hashed as raw bytes (equals sha256sum of a file read with fread '*uint8').
%   Equal hashes mean bitwise-equal arrays (same size and values).
%   No Java (MATLAB R2026b ships without a Java runtime): the bytes go to a temporary file
%   hashed by the operating system (certutil on Windows, sha256sum or shasum elsewhere).
%
% Author: Hoang Nhut Huynh

if isa(x, 'uint8')
    b = x(:);
else
    x = double(full(x(:)));
    b = typecast([real(x); imag(x)], 'uint8');
end
f = [tempname '.bin'];
fid = fopen(f, 'w'); fwrite(fid, b, 'uint8'); fclose(fid);
c = onCleanup(@() delete(f)); %#ok<NASGU>
if ispc
    [st, out] = system(['certutil -hashfile "' f '" SHA256']);
else
    [st, out] = system(['sha256sum "' f '" 2>/dev/null || shasum -a 256 "' f '"']);
end
tok = regexp(lower(strrep(out, ' ', '')), '[0-9a-f]{64}', 'match', 'once');
if st ~= 0 || isempty(tok)
    error('kt_hash: system SHA-256 failed: %s', out);
end
h = tok;
end
