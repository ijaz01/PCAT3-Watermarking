function C = computational_complexity(H, logo, key, nRuns, preset)
%COMPUTATIONAL_COMPLEXITY  Timing of the scheme and its scaling with host size.
%   C = COMPUTATIONAL_COMPLEXITY(H, LOGO, KEY, NRUNS, PRESET)
%     C.keySchedule, C.embed, C.extract   median times (s) over NRUNS runs, 512x512
%     C.samples      generator samples per key (Theorem 10 count)
%     C.scaling      table [N, embed s, extract s] for N x N hosts, N = 256, 512, 1024
%                    (host resampled bilinearly; grid N/8 x N/8)
%     C.platform     interpreter and version string
%   Times depend on the machine; report them with C.platform.
if nargin < 4 || isempty(nRuns), nRuns = 5; end
if nargin < 5, preset = 'colour'; end
P = default_parameters(preset);
W = watermark_preprocessing(logo, P);
tk = zeros(1, nRuns); te = tk; tx = tk;
for r = 1:nRuns
    clear key_schedule                      % empty the session cache: time a cold schedule
    t0 = tic; KS = key_schedule(key, P); tk(r) = toc(t0);
    [Hw, ie] = watermark_embedding(H, W, KS, P); te(r) = ie.time;
    [~, ix] = watermark_extraction(Hw, KS, P); tx(r) = ix.time;
end
C.keySchedule = median(tk); C.embed = median(te); C.extract = median(tx);
nb = prod(P.grid);
C.samples = P.planes*P.rounds*sum(P.grid) + nb*(2*P.L + P.B);
sz = [256 512 1024]; C.scaling = zeros(numel(sz), 3);
for i = 1:numel(sz)
    Q = P; Q.hostSize = [sz(i) sz(i)]; Q.grid = Q.hostSize/Q.block;
    Hs = resize_bilinear(H, Q.hostSize);
    Ws = watermark_preprocessing(resize_bilinear(logo, 2*Q.grid), Q);
    KS = key_schedule(key, Q);
    [Hw, ie] = watermark_embedding(Hs, Ws, KS, Q);
    [~, ix] = watermark_extraction(Hw, KS, Q);
    C.scaling(i, :) = [sz(i) ie.time ix.time];
end
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    C.platform = ['GNU Octave ' OCTAVE_VERSION];
else
    C.platform = ['MATLAB ' version];
end
end
