function set_seed(s)
%SET_SEED  Seed RAND and RANDN for reproducible attacks (MATLAB and Octave).
%   Note: MATLAB and Octave generate different streams for the same seed;
%   results are reproducible on one platform, not across platforms.
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('twister', s); randn('twister', s); %#ok<RAND>
else
    rng(s, 'twister');
end
end
