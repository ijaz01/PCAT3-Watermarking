function R = chaotic_sequence_analysis(key, P, figfile)
%CHAOTIC_SEQUENCE_ANALYSIS  Statistics of the keyed PCAT3 stream (finite precision).
%   R = CHAOTIC_SEQUENCE_ANALYSIS(KEY, P, FIGFILE) on the 'embed' stream:
%     R.chi2p, R.entropy   256-bin uniformity (Pearson chi-square, Wilson-Hilferty p)
%                          and histogram entropy (max 8 bits), 2^20 samples
%     R.acmax              max |autocorrelation|, lags 1..100
%     R.nist               NIST_TESTS on 10^6 bits (top 8 bits of 125 000 samples)
%     R.keySens            fraction of differing samples and of differing bits
%                          when one bit of KEY is flipped
%     R.cycles             median eventual cycle length of PCAT3 when every
%                          coordinate is rounded to k bits, k = 4..9 (8 seeds)
%     R.refHash            SHA-256 of the first 10^5 samples as IEEE hex strings
%                          (compare between MATLAB and Octave: Proposition 4)
%   These are empirical results (not covered by the theorems).
if nargin < 2 || isempty(P), P = default_parameters(); end
[g, info] = chaotic_sequence_generator(key, 'embed', 2^20, P);
R.eps = info.eps;
cnt = accumarray(min(floor(g*256), 255) + 1, 1, [256 1]); E = numel(g)/256;
chi = sum((cnt - E).^2)/E; k = 255;
R.chi2 = chi; R.chi2p = 0.5*erfc(((chi/k)^(1/3) - (1 - 2/(9*k)))/sqrt(2/(9*k))/sqrt(2));
p = cnt/sum(cnt); p = p(p > 0); R.entropy = -sum(p.*log2(p));
v = g - mean(g); ac = zeros(101, 1);
for L = 0:100, ac(L+1) = sum(v(1:end-L).*v(1+L:end))/sum(v.^2); end
R.ac = ac; R.acmax = max(abs(ac(2:end)));
% NIST on 10^6 bits
y = floor(g(1:125000)*256); bits = zeros(8, 125000);
for j = 1:8, bits(j, :) = bitand(bitshift(y.', -(8-j)), 1); end
R.nist = nist_tests(bits(:));
% key sensitivity: flip the lowest bit of the last key character
k2 = key; k2(end) = char(bitxor(double(k2(end)), 1));
g2 = chaotic_sequence_generator(k2, 'embed', 1e5, P);
R.keySens.sampleDiff = mean(g(1:1e5) ~= g2);
b1 = bitand(floor(g(1:1e5)*256), 1); b2 = bitand(floor(g2*256), 1);
R.keySens.bitDiff = mean(b1 ~= b2);
% reduced-precision cycles of the map itself (Brent), k bits per coordinate
R.cycleBits = 4:9; R.cycles = zeros(size(R.cycleBits));
for i = 1:numel(R.cycleBits)
    kb = R.cycleBits(i); lens = zeros(1, 8);
    for s = 1:8
        x0 = round([0.11*s; 0.37; 0.73] * 2^kb)/2^kb; x0 = mod(x0, 1);
        lens(s) = brent_cycle(@(x) round(chaotic_system('step', x, info.eps)*2^kb)/2^kb, x0, 4^kb*2^kb);
    end
    R.cycles(i) = median(lens);
end
% reference hash of the stream (bit-exact comparison across platforms)
hx = num2hex(g(1:1e5)); R.refHash = sha256_hex(reshape(hx.', 1, []));
if nargin >= 3 && ~isempty(figfile)
    f = figure('Visible', 'off', 'Position', [0 0 1200 360]);
    subplot(1, 3, 1); bar(((1:256)-0.5)/256, cnt/E, 1, 'EdgeColor', 'none'); hold on; plot([0 1], [1 1], 'k-'); hold off;
    xlim([0 1]); xlabel('g'); ylabel('count / uniform'); title(sprintf('Histogram, H = %.4f bits', R.entropy));
    subplot(1, 3, 2); stem(0:100, ac, 'Marker', 'none'); hold on; b = 1.96/sqrt(numel(g));
    plot([0 100], [b b], 'r:', [0 100], -[b b], 'r:'); hold off; ylim([-0.05 1]);
    xlabel('lag'); ylabel('autocorrelation'); title(sprintf('max |AC| = %.4f', R.acmax));
    subplot(1, 3, 3); semilogy(R.cycleBits, R.cycles, 'o-', R.cycleBits, 2.^(1.5*R.cycleBits), 'k--');
    xlabel('bits per coordinate k'); ylabel('median cycle length'); legend({'PCAT3', '2^{3k/2} (random map)'}, 'Location', 'northwest');
    title('Finite-precision cycles');
    print(f, figfile, '-dpng', '-r300'); close(f);
end
end

function lam = brent_cycle(F, x0, maxit)
power = 1; lam = 1; tort = x0; hare = F(x0); it = 1;
while ~isequal(hare, tort)
    if power == lam, tort = hare; power = 2*power; lam = 0; end
    hare = F(hare); lam = lam + 1; it = it + 1;
    if it > maxit, lam = NaN; return; end
end
end
