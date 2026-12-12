function ok = run_unit_tests()
%RUN_UNIT_TESTS  Self-tests of every theorem-level property of the implementation.
%   OK = RUN_UNIT_TESTS() prints PASS/FAIL per test and returns true if all
%   pass. Requires the folder ./images (peppers.png and a logo).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'Functions'));
P = default_parameters('colour'); key = 'unit-test-key';
res = {};

% 1 SHA-256 FIPS 180-4 test vector
res(end+1,:) = {'SHA-256("abc") test vector', strcmp(sha256_hex('abc'), ...
    'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')};
% 2 PCAT3 inverse (Proposition 1)
rng_state(1); err = 0;
for i = 1:1000
    x = rand(3,1); e = 0.3 + 0.3*rand;
    z = chaotic_system('inverse', chaotic_system('step', x, e), e);
    err = max(err, max(min(abs(z - x), 1 - abs(z - x))));
end
res(end+1,:) = {sprintf('F^-1(F(x)) = x (max error %.1e)', err), err < 1e-12};
% 3 det DF = 1 (Proposition 2)
d = zeros(1,1000);
for i = 1:1000, d(i) = det(chaotic_system('jacobian', rand(3,1), 0.6)); end
res(end+1,:) = {'det DF = 1 (Proposition 2)', max(abs(d - 1)) < 1e-12};
% 4 generator = chaotic_system step, bit-identical (Proposition 4)
[g, info] = chaotic_sequence_generator(key, 'embed', 30, P);
x = info.x0; for i = 1:P.nTransient, x = chaotic_system('step', x, info.eps); end
y = zeros(30,1); c = 0;
while c < 30
    for t = 1:P.tau, x = chaotic_system('step', x, info.eps); end
    y(c+1:c+3) = x; c = c + 3;
end
res(end+1,:) = {'generator == chaotic_system step (bit-identical)', isequal(g, y)};
% 5 determinism
res(end+1,:) = {'same key -> identical stream', isequal(g, chaotic_sequence_generator(key, 'embed', 30, P))};
res(end+1,:) = {'eps inside proven range', info.eps >= P.epsRange(1) && info.eps <= P.epsRange(2) && P.epsRange(2) < 0.628};
% 6 permutation equals explicit row/column shifts, and inverts (Theorem 2)
[D, S, T] = generate_permutation(key, 'perm|p=1', 64, 64, 2, P);
X = reshape(1:4096, 64, 64); Y = X;
for r = 1:2, Y = column_cyclic_permutation(row_cyclic_permutation(Y, S(r,:)), T(r,:)); end
res(end+1,:) = {'index map == R_s then C_t (2 rounds)', isequal(apply_permutation(X, D), Y)};
res(end+1,:) = {'inverse permutation restores input', isequal(inverse_permutation(apply_permutation(X, D), D), X)};
% 7 DCT orthonormal
C = dct8_matrix(); res(end+1,:) = {'C8 orthonormal', norm(C*C.' - eye(8)) < 1e-12};
% 8 STDM directions orthonormal (Lemma 4)
KS = key_schedule(key, P); okU = true;
for k = [1 100 4096]
    U = zeros(P.L, P.B);
    for j = 1:P.B, r = KS.sel(:, j, k); U(r, j) = KS.sgn(r, k)/sqrt(P.L/P.B); end
    okU = okU && norm(U.'*U - eye(P.B)) < 1e-12;
end
res(end+1,:) = {'u_{k,j} orthonormal (Lemma 4)', okU};
% 9 no-attack exact recovery and PSNR bound (Theorems 6-7), both presets
hf = fullfile(here, 'images', 'peppers.png'); if ~exist(hf, 'file'), hf = fullfile(here, 'images', 'kodak', 'kodim01.png'); end
H = imread(hf); logo = imread(fullfile(here, 'images', 'qau_logo.png'));
for pr = {'colour', 'binary'}
    Pp = default_parameters(pr{1}); W = watermark_preprocessing(logo, Pp); KSp = key_schedule(key, Pp);
    [Hw, ie] = watermark_embedding(H, W, KSp, Pp);
    M = image_quality_metrics(W, watermark_extraction(Hw, KSp, Pp), 'bits');
    Q = image_quality_metrics(H, Hw);
    bound = 20*log10(255/(sqrt(Pp.B)*Pp.Delta/16 + 0.5));
    res(end+1,:) = {sprintf('[%s] BER = 0 without attack (clipped samples: %d)', pr{1}, ie.clipped), M.ber == 0};
    res(end+1,:) = {sprintf('[%s] PSNR %.2f dB >= worst-case bound %.2f dB', pr{1}, Q.psnr, bound), Q.psnr >= bound};
    Mw = image_quality_metrics(W, watermark_extraction(Hw, key_schedule([key 'x'], Pp), Pp), 'bits');
    res(end+1,:) = {sprintf('[%s] wrong key BER %.3f in [0.45, 0.55]', pr{1}, Mw.ber), abs(Mw.ber - 0.5) < 0.05};
end

ok = true;
for i = 1:size(res, 1)
    if res{i,2}, s = 'PASS'; else, s = 'FAIL'; ok = false; end
    fprintf('[%s] %s\n', s, res{i,1});
end
fprintf('%d/%d tests passed\n', sum([res{:,2}]), size(res,1));
end

function rng_state(s)
set_seed(s);
end
