function n = largest_component(E)
%LARGEST_COMPONENT  Size of the largest 4-connected component of true pixels in E
%   (replacement for BWLABEL/REGIONPROPS, no toolbox).
E = logical(E); [h, w] = size(E); seen = false(h, w); n = 0;
for s = find(E).'
    if seen(s), continue; end
    stack = s; seen(s) = true; c = 0;
    while ~isempty(stack)
        p = stack(end); stack(end) = []; c = c + 1;
        [i, j] = ind2sub([h w], p);
        nb = [i-1 j; i+1 j; i j-1; i j+1];
        nb = nb(nb(:,1) >= 1 & nb(:,1) <= h & nb(:,2) >= 1 & nb(:,2) <= w, :);
        q = sub2ind([h w], nb(:,1), nb(:,2));
        q = q(E(q) & ~seen(q)); seen(q) = true; stack = [stack; q]; %#ok<AGROW>
    end
    n = max(n, c);
end
end
