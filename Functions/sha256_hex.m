function h = sha256_hex(msg)
%SHA256_HEX  SHA-256 digest (FIPS 180-4) of a character string, as 64 hex digits.
%   H = SHA256_HEX(MSG) hashes the bytes of MSG (characters 0..255).
%   MATLAB: uses java.security.MessageDigest (Java is enabled by default in
%   R2021a; no toolbox). GNU Octave: uses the built-in HASH function.
%   RUN_UNIT_TESTS checks the FIPS test vector for 'abc'.

if ~ischar(msg) || (~isempty(msg) && ~isrow(msg))
    error('sha256_hex:input', 'Input must be a character row vector.');
end
if any(double(msg) > 255)
    error('sha256_hex:range', 'Only 8-bit characters are supported.');
end
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    h = lower(hash('sha256', msg));
else
    md = java.security.MessageDigest.getInstance('SHA-256');
    d  = md.digest(uint8(double(msg)));            % Java byte[] -> int8 column
    d  = typecast(int8(d(:)'), 'uint8');
    h  = lower(reshape(dec2hex(d, 2).', 1, []));
end
end
