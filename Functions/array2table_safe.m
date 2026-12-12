function out = array2table_safe(A, names)
%ARRAY2TABLE_SAFE  ARRAY2TABLE in MATLAB; a formatted char matrix in Octave.
if exist('OCTAVE_VERSION', 'builtin') == 0
    out = array2table(A, 'VariableNames', names);
else
    out = sprintf('%12s', names{:});
    for i = 1:size(A, 1), out = char(out, sprintf('%12.4g', A(i, :))); end
end
end
