function z = zigzag8()
%ZIGZAG8  Linear (column-major) indices of an 8x8 block in JPEG zig-zag order.
%   z(1) is the DC term (row 0, col 0); z(2) = (0,1); z(3) = (1,0); ...
z = zeros(1, 64); k = 1;
for s = 0:14
    if mod(s, 2) == 0
        rows = min(s,7):-1:max(0,s-7);
    else
        rows = max(0,s-7):min(s,7);
    end
    for i = rows
        j = s - i;
        z(k) = j*8 + i + 1;
        k = k + 1;
    end
end
end
