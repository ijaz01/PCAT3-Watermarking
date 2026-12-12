function S = security_analysis(H, Hw, W, key, P)
%SECURITY_ANALYSIS  Key-sensitivity, wrong-key and statistical-detectability tests.
%   S = SECURITY_ANALYSIS(H, HW, W, KEY, P)
%     S.correct        BER/NC with the correct key (no attack)
%     S.oneBitKey      BER/NC when one bit of KEY is flipped (complete schedule changes)
%     S.wrongEmbed     correct permutation, wrong dithers/directions (Theorem 9 case)
%     S.wrongPerm      correct dithers/directions, wrong permutation
%     S.randomKeys     BER of 10 random wrong keys (mean, min, max): threshold data
%     S.histDist       L1 distance between normalised RGB histograms of H and HW
%     S.entropy        [entropy(H) entropy(HW)] (mean over channels, bits)
%     S.corr           adjacent-pixel correlation (horizontal, vertical, diagonal) of
%                      luma, rows: H, HW
%     S.wmCorr         adjacent-bit correlation of the watermark plane 1, before and
%                      after the keyed permutation (decorrelation, Theorem 4)
KS = key_schedule(key, P);
S.correct = image_quality_metrics(W, watermark_extraction(Hw, KS, P), 'bits');
k2 = key; k2(end) = char(bitxor(double(k2(end)), 1));
KS2 = key_schedule(k2, P);
S.oneBitKey = image_quality_metrics(W, watermark_extraction(Hw, KS2, P), 'bits');
KSa = KS2; KSa.perm = KS.perm;                 % wrong embedding material only
S.wrongEmbed = image_quality_metrics(W, watermark_extraction(Hw, KSa, P), 'bits');
KSb = KS; KSb.perm = KS2.perm;                 % wrong permutation only
S.wrongPerm = image_quality_metrics(W, watermark_extraction(Hw, KSb, P), 'bits');
ber = zeros(1, 10);
for i = 1:10
    kr = sprintf('random-wrong-key-%02d-%s', i, key);
    M = image_quality_metrics(W, watermark_extraction(Hw, key_schedule(kr, P), P), 'bits');
    ber(i) = M.ber;
end
S.randomKeys = [mean(ber) min(ber) max(ber)];
h1 = zeros(256, 3); h2 = h1;
for c = 1:3
    h1(:, c) = accumarray(double(reshape(H(:,:,c), [], 1)) + 1, 1, [256 1]);
    h2(:, c) = accumarray(double(reshape(Hw(:,:,c), [], 1)) + 1, 1, [256 1]);
end
h1 = h1/sum(h1(:,1)); h2 = h2/sum(h2(:,1));
S.histDist = sum(abs(h1(:) - h2(:)))/3;
ent = @(h) -sum(h(h > 0).*log2(h(h > 0)));
S.entropy = [mean([ent(h1(:,1)) ent(h1(:,2)) ent(h1(:,3))]), mean([ent(h2(:,1)) ent(h2(:,2)) ent(h2(:,3))])];
S.corr = [adjcorr(H, P); adjcorr(Hw, P)];
w = double(W(:,:,1)); wt = double(apply_permutation(W(:,:,1), KS.perm{1}));
S.wmCorr = [cc(w(:,1:end-1), w(:,2:end)), cc(wt(:,1:end-1), wt(:,2:end))];
end

function r = adjcorr(I, P)
Y = P.lumaW(1)*double(I(:,:,1)) + P.lumaW(2)*double(I(:,:,2)) + P.lumaW(3)*double(I(:,:,3));
r = [cc(Y(:,1:end-1), Y(:,2:end)), cc(Y(1:end-1,:), Y(2:end,:)), cc(Y(1:end-1,1:end-1), Y(2:end,2:end))];
end

function r = cc(a, b)
a = a(:) - mean(a(:)); b = b(:) - mean(b(:)); r = sum(a.*b)/sqrt(sum(a.^2)*sum(b.^2));
end
