%PAPER_EXPERIMENTS  Experiments of the paper: 28-host dataset, theory
%versus measurement, ablations and additional chaos figures.
%
%   >> Paper_Experiments            (MATLAB R2021a or GNU Octave >= 6)
%   Every experiment stores a checkpoint in results/experiments/ and is skipped when
%   it exists, so the script can be re-run after an interruption.
%   Outputs: results/experiments/*.csv, results/experiments/experiment_results.mat,
%            figures/experiments/*.png (300 dpi).
%
%   E1  robustness of both presets on 28 hosts
%   E2  PSNR versus Delta: measured vs Theorem 7 (expected and worst case),
%       with BER under JPEG 50/75 and Gaussian noise (trade-off curves)
%   E3  BER under Gaussian noise: measured vs the exact law of Theorem 8
%   E4  pair dispersion of the keyed RCWCP for R = 1,2,3 (PCAT3 and ideal shifts)
%   E5  cropping damage in the recovered logo with and without permutation (Cor. 3)
%   E6  band ablation: zig-zag 11-31 vs 2-22
%   E7  generator ablation: PCAT3 vs logistic map vs Mersenne Twister
%   E8  chaos figures: time series, initial-condition and parameter sensitivity
%   E9  literature baselines (DM-QIM, Dong et al. 2024) on all hosts

clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, 'Functions'));
rd = fullfile(here, 'results', 'experiments'); fd = fullfile(here, 'figures', 'experiments');
if ~exist(rd, 'dir'), mkdir(rd); end
if ~exist(fd, 'dir'), mkdir(fd); end
if exist('OCTAVE_VERSION', 'builtin') ~= 0, graphics_toolkit('gnuplot'); end
set(0, 'defaultfigurevisible', 'off');
ck = @(name) fullfile(rd, ['ck_' name '.mat']);

KEY  = 'QAU-watermark-demo-key-2026';
logo = imread(fullfile(here, 'images', 'qau_logo.png'));
sipi = {'peppers', 'baboon', 'airplane', 'sailboat'};
names = sipi; files = cellfun(@(s) fullfile(here, 'images', [s '.png']), sipi, 'UniformOutput', false);
for i = 1:24
    names{end+1} = sprintf('kodim%02d', i); %#ok<SAGROW>
    files{end+1} = fullfile(here, 'images', 'kodak', sprintf('kodim%02d.png', i)); %#ok<SAGROW>
end
miss = files(~cellfun(@(f) exist(f, 'file') == 2, files));
if ~isempty(miss), error('Missing %s: download the USC-SIPI test images first (see README.md).', miss{1}); end
hosts = cellfun(@imread, files, 'UniformOutput', false);
fprintf('Dataset: %d hosts\n', numel(hosts));

%% E1 robustness on all hosts -----------------------------------------------------
E1 = struct([]);
for h = 1:numel(hosts)
    f = ck(['E1_' names{h}]);
    if exist(f, 'file'), load(f); else
        fprintf('E1 %s\n', names{h});
        Th = comparison_analysis(hosts(h), names(h), logo, KEY, {'colour', 'binary'}, 7);
        save(f, 'Th');
    end
    if isempty(E1), E1 = Th; else, E1 = [E1 Th]; end %#ok<AGROW>
end
A = attack_suite(); meths = {'colour', 'binary'};
fid = fopen(fullfile(rd, 'E1_robustness_summary.csv'), 'w');
fprintf(fid, 'attack,colour_BER_mean,colour_BER_std,binary_BER_mean,binary_BER_std,colour_NC_mean,binary_NC_mean\n');
for a = 1:size(A, 1)
    row = {E1(1).attack{a}}; bm = zeros(1,2); bs = bm; nm = bm;
    for m = 1:2
        sel = E1(strcmp({E1.method}, meths{m}));
        b = arrayfun(@(e) e.ber(a), sel); n = arrayfun(@(e) e.nc(a), sel);
        bm(m) = mean(b); bs(m) = std(b); nm(m) = mean(n);
    end
    fprintf(fid, '"%s",%.5f,%.5f,%.5f,%.5f,%.4f,%.4f\n', row{1}, bm(1), bs(1), bm(2), bs(2), nm);
end
fclose(fid);
fid = fopen(fullfile(rd, 'E1_imperceptibility_summary.csv'), 'w');
fprintf(fid, 'method,PSNR_mean,PSNR_std,PSNR_min,SSIM_mean,SSIM_std,SSIM_min,payload_bits,bpp,clipped_mean\n');
for m = 1:2
    sel = E1(strcmp({E1.method}, meths{m}));
    p = [sel.psnr]; s = [sel.ssim];
    fprintf(fid, '%s,%.3f,%.3f,%.3f,%.5f,%.5f,%.5f,%d,%.5f,%.1f\n', meths{m}, mean(p), std(p), min(p), mean(s), std(s), min(s), ...
        sel(1).payloadBits, sel(1).payloadBits/512^2, mean([sel.clipped]));
end
fclose(fid);

%% E2 PSNR and robustness versus Delta (Theorem 7) ---------------------------------
if exist(ck('E2'), 'file'), load(ck('E2')); else
    fprintf('E2 Delta sweep\n');
    Ds = 20:10:80; E2 = struct('preset', {}, 'Delta', {}, 'psnr', {}, 'pred', {}, 'worst', {}, 'jpeg75', {}, 'jpeg50', {}, 'gauss', {});
    for pr = {'colour', 'binary'}
        for D = Ds
            P = default_parameters(pr{1}); P.Delta = D;
            W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
            ps = zeros(1,4); j75 = ps; j50 = ps; gs = ps;
            for h = 1:4
                Hw = watermark_embedding(hosts{h}, W, KS, P); Q = image_quality_metrics(hosts{h}, Hw); ps(h) = Q.psnr;
                M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw, 'jpeg', 75), KS, P), 'bits'); j75(h) = M.ber;
                M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw, 'jpeg', 50), KS, P), 'bits'); j50(h) = M.ber;
                M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw, 'gaussian', 0.001, 11), KS, P), 'bits'); gs(h) = M.ber;
            end
            E2(end+1) = struct('preset', pr{1}, 'Delta', D, 'psnr', mean(ps), ...
                'pred', 10*log10(255^2/(P.B*D^2/768 + 1/12)), 'worst', 20*log10(255/(sqrt(P.B)*D/16 + 0.5)), ...
                'jpeg75', mean(j75), 'jpeg50', mean(j50), 'gauss', mean(gs)); %#ok<SAGROW>
        end
    end
    save(ck('E2'), 'E2');
end
fid = fopen(fullfile(rd, 'E2_delta_sweep.csv'), 'w');
fprintf(fid, 'preset,Delta,PSNR_measured,PSNR_expected_Thm7,PSNR_worst_Thm7,BER_jpeg75,BER_jpeg50,BER_gauss0.001\n');
for i = 1:numel(E2), e = E2(i); fprintf(fid, '%s,%d,%.3f,%.3f,%.3f,%.5f,%.5f,%.5f\n', e.preset, e.Delta, e.psnr, e.pred, e.worst, e.jpeg75, e.jpeg50, e.gauss); end
fclose(fid);
f = figure('Position', [0 0 1100 420]);
subplot(1,2,1); hold on; mk = {'o-', 's-'}; PN = {'colour', 'binary'};
for q = 1:2
    s = E2(strcmp({E2.preset}, PN{q}));
    plot([s.Delta], [s.psnr], mk{q}, [s.Delta], [s.pred], 'k--', [s.Delta], [s.worst], 'k:');
end
hold off; xlabel('\Delta'); ylabel('PSNR (dB)'); grid on;
legend({'colour measured', 'colour expected (Thm 7)', 'colour worst case (Thm 7)', 'binary measured', 'binary expected', 'binary worst case'}, 'Location', 'northeast');
title('Imperceptibility vs \Delta (mean of 4 hosts)');
subplot(1,2,2); hold on;
for q = 1:2
    s = E2(strcmp({E2.preset}, PN{q}));
    plot([s.psnr], [s.jpeg50], mk{q}, [s.psnr], [s.gauss], [mk{q}(1) '--']);
end
hold off; xlabel('PSNR (dB)'); ylabel('BER'); grid on;
legend({'colour, JPEG 50', 'colour, Gaussian 0.001', 'binary, JPEG 50', 'binary, Gaussian 0.001'}, 'Location', 'northwest');
title('Imperceptibility-robustness trade-off');
print(f, fullfile(fd, 'E2_delta_tradeoff.png'), '-dpng', '-r300'); close(f);

%% E3 Gaussian noise: measured vs Theorem 8 -----------------------------------------
if exist(ck('E3'), 'file'), load(ck('E3')); else
    fprintf('E3 Gaussian noise vs theory\n');
    vs = [0.0001 0.0002 0.0005 0.001 0.002 0.005 0.01]; E3 = struct('preset', {}, 'v', {}, 'ber', {}, 'theory', {});
    for pr = {'colour', 'binary'}
        P = default_parameters(pr{1}); W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
        Hw = cell(1,4); for h = 1:4, Hw{h} = watermark_embedding(hosts{h}, W, KS, P); end
        for v = vs
            b = zeros(1,4);
            for h = 1:4
                M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw{h}, 'gaussian', v, 100+h), KS, P), 'bits'); b(h) = M.ber;
            end
            sY = sqrt(sum(P.lumaW.^2) * ((255^2)*v + 1/12));   % noise + rounding of the attacked image
            E3(end+1) = struct('preset', pr{1}, 'v', v, 'ber', mean(b), 'theory', qim_error_prob(P.Delta, sY)); %#ok<SAGROW>
        end
    end
    save(ck('E3'), 'E3');
end
fid = fopen(fullfile(rd, 'E3_gaussian_theory.csv'), 'w');
fprintf(fid, 'preset,variance,BER_measured,BER_Theorem8_exact\n');
for i = 1:numel(E3), fprintf(fid, '%s,%.4g,%.5f,%.5f\n', E3(i).preset, E3(i).v, E3(i).ber, E3(i).theory); end
fclose(fid);
f = figure('Position', [0 0 600 420]); hold on; mk = {'o-', 's-'}; PN = {'colour', 'binary'};
for q = 1:2
    s = E3(strcmp({E3.preset}, PN{q}));
    semilogx([s.v], [s.ber], mk{q}, [s.v], [s.theory], 'k--');
end
set(gca, 'XScale', 'log'); hold off; grid on; xlabel('noise variance (IMNOISE scale)'); ylabel('BER');
legend({'colour measured', 'colour, Theorem 8', 'binary measured', 'binary, Theorem 8'}, 'Location', 'northwest');
title('Gaussian noise: measurement vs theory (mean of 4 hosts)');
print(f, fullfile(fd, 'E3_gaussian_theory.png'), '-dpng', '-r300'); close(f);

%% E4 pair dispersion versus rounds (Theorem 4, Proposition 5) -------------------------
if exist(ck('E4'), 'file'), load(ck('E4')); else
    fprintf('E4 permutation rounds\n');
    m = 64; P = default_parameters('colour');
    [J, I] = meshgrid(0:m-1); idx = sub2ind([m m], I(:)+1, J(:)+1);
    pairs = [idx(I(:) < m-1), idx(I(:) < m-1) + 1; idx(J(:) < m-1), idx(J(:) < m-1) + m];   % vertical and horizontal neighbours
    E4 = struct('source', {}, 'R', {}, 'stillAdjacent', {}, 'sameColOffset', {}, 'tvDist', {});
    % reference: distance distribution between two distinct uniform cells
    rng_ref = ref_distance_hist(m);
    for src = {'PCAT3', 'ideal'}
        for R = 1:3
            nk = 20; adj = zeros(1, nk); tv = adj;
            for kk = 1:nk
                if strcmp(src{1}, 'PCAT3')
                    D = generate_permutation(sprintf('%s-%d', KEY, kk), 'perm|p=1', m, m, R, P);
                else
                    set_seed(1000 + kk); D = ideal_permutation(m, R);
                end
                [ra, ca] = ind2sub([m m], D(pairs(:,1))); [rb, cb] = ind2sub([m m], D(pairs(:,2)));
                dr = min(mod(ra-rb, m), mod(rb-ra, m)); dc = min(mod(ca-cb, m), mod(cb-ca, m));
                adj(kk) = mean(dr + dc == 1);
                hcount = accumarray(dr(:) + dc(:) + 1, 1, [m+1 1]); hcount = hcount/sum(hcount);
                tv(kk) = 0.5*sum(abs(hcount - rng_ref));
            end
            % same-row pairs: fraction whose column offset is unchanged (Prop. 5 says 1 for R = 1)
            hp = pairs(pairs(:,2) - pairs(:,1) == m, :);
            off = zeros(1, nk);
            for kk = 1:nk
                if strcmp(src{1}, 'PCAT3')
                    D = generate_permutation(sprintf('%s-%d', KEY, kk), 'perm|p=1', m, m, R, P);
                else
                    set_seed(1000 + kk); D = ideal_permutation(m, R);
                end
                [~, ca] = ind2sub([m m], D(hp(:,1))); [~, cb] = ind2sub([m m], D(hp(:,2)));
                off(kk) = mean(mod(cb - ca, m) == 1);
            end
            E4(end+1) = struct('source', src{1}, 'R', R, 'stillAdjacent', mean(adj), 'sameColOffset', mean(off), 'tvDist', mean(tv)); %#ok<SAGROW>
        end
    end
    save(ck('E4'), 'E4');
end
fid = fopen(fullfile(rd, 'E4_rounds.csv'), 'w');
fprintf(fid, 'shifts,rounds,frac_neighbours_still_adjacent,frac_row_pairs_same_column_offset,TV_distance_hist_vs_uniform\n');
for i = 1:numel(E4), fprintf(fid, '%s,%d,%.5f,%.5f,%.5f\n', E4(i).source, E4(i).R, E4(i).stillAdjacent, E4(i).sameColOffset, E4(i).tvDist); end
fclose(fid);

%% E5 cropping damage with and without permutation (Corollary 3) ------------------------
if exist(ck('E5'), 'file'), load(ck('E5')); else
    fprintf('E5 crop dispersion\n');
    E5 = struct('preset', {}, 'R', {}, 'ber', {}, 'largestCluster', {}, 'adjErrPairs', {});
    for pr = {'colour', 'binary'}
        for R = [0 1 2]
            P = default_parameters(pr{1}); P.rounds = max(R, 1);
            W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
            if R == 0, for p = 1:numel(KS.perm), KS.perm{p} = reshape(1:prod(P.grid), P.grid); end, end
            b = zeros(1,4); lc = b; ae = b;
            for h = 1:4
                Hw = watermark_embedding(hosts{h}, W, KS, P);
                Wr = watermark_extraction(robustness_attacks(Hw, 'crop', [0.25 1]), KS, P);
                E = any(Wr ~= W, 3); b(h) = mean(E(:));
                lc(h) = largest_component(E) / numel(E);
                ae(h) = mean([reshape(E(:,1:end-1) & E(:,2:end), [], 1); reshape(E(1:end-1,:) & E(2:end,:), [], 1)]);
            end
            E5(end+1) = struct('preset', pr{1}, 'R', R, 'ber', mean(b), 'largestCluster', mean(lc), 'adjErrPairs', mean(ae)); %#ok<SAGROW>
        end
    end
    save(ck('E5'), 'E5');
end
fid = fopen(fullfile(rd, 'E5_crop_dispersion.csv'), 'w');
fprintf(fid, 'preset,rounds,cell_error_rate,largest_error_cluster_fraction,adjacent_error_pairs\n');
for i = 1:numel(E5), fprintf(fid, '%s,%d,%.5f,%.5f,%.5f\n', E5(i).preset, E5(i).R, E5(i).ber, E5(i).largestCluster, E5(i).adjErrPairs); end
fclose(fid);
f = figure('Position', [0 0 1000 360]);
for R = [0 1 2]
    P = default_parameters('colour'); P.rounds = max(R, 1); W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
    if R == 0, for p = 1:numel(KS.perm), KS.perm{p} = reshape(1:prod(P.grid), P.grid); end, end
    Wr = watermark_extraction(robustness_attacks(watermark_embedding(hosts{1}, W, KS, P), 'crop', [0.25 1]), KS, P);
    subplot(1, 3, R+1); image(planes_to_rgb(Wr)); axis image off;
    title(sprintf('R = %d rounds, 25%% crop', R));
end
print(f, fullfile(fd, 'E5_crop_dispersion.png'), '-dpng', '-r300'); close(f);

%% E6 band ablation ---------------------------------------------------------------------------
if exist(ck('E6'), 'file'), load(ck('E6')); else
    fprintf('E6 band ablation\n');
    atk = {'jpeg', 75; 'jpeg', 50; 'gaussian', 0.001; 'median', 3; 'gaussfilt', 0.8; 'crop', [0.25 1]};
    E6 = struct('preset', {}, 'band', {}, 'psnr', {}, 'ber', {});
    for pr = {'colour', 'binary'}
        for band = {11:31, 2:22, 2:7}
            P = default_parameters(pr{1}); P.zigzagRange = band{1}; P.L = numel(band{1});
            W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
            ps = zeros(1,4); bb = zeros(4, size(atk,1));
            for h = 1:4
                Hw = watermark_embedding(hosts{h}, W, KS, P); Q = image_quality_metrics(hosts{h}, Hw); ps(h) = Q.psnr;
                for a = 1:size(atk,1)
                    M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw, atk{a,1}, atk{a,2}, 20+a), KS, P), 'bits'); bb(h,a) = M.ber;
                end
            end
            E6(end+1) = struct('preset', pr{1}, 'band', sprintf('%d-%d', band{1}(1), band{1}(end)), 'psnr', mean(ps), 'ber', mean(bb, 1)); %#ok<SAGROW>
        end
    end
    save(ck('E6'), 'E6');
end
fid = fopen(fullfile(rd, 'E6_band_ablation.csv'), 'w');
fprintf(fid, 'preset,zigzag_band,PSNR,BER_jpeg75,BER_jpeg50,BER_gauss0.001,BER_median3,BER_gaussfilt0.8,BER_crop25\n');
for i = 1:numel(E6), fprintf(fid, '%s,%s,%.3f,%s\n', E6(i).preset, E6(i).band, E6(i).psnr, sprintf('%.5f,', E6(i).ber)); end
fclose(fid);

%% E7 generator ablation ---------------------------------------------------------------------
if exist(ck('E7'), 'file'), load(ck('E7')); else
    fprintf('E7 generator ablation\n');
    E7 = struct('generator', {}, 'chi2p', {}, 'entropy', {}, 'acmax', {}, 'berJpeg50', {}, 'berWrongKey', {}, 'tGen', {});
    for gen = {'pcat3', 'logistic', 'rand'}
        P = default_parameters('colour'); P.generator = gen{1};
        t0 = tic; g = chaotic_sequence_generator(KEY, 'embed', 2^18, P); tg = toc(t0);
        cnt = accumarray(min(floor(g*256), 255) + 1, 1, [256 1]); Ec = numel(g)/256; chi = sum((cnt - Ec).^2)/Ec; k = 255;
        chip = 0.5*erfc(((chi/k)^(1/3) - (1 - 2/(9*k)))/sqrt(2/(9*k))/sqrt(2));
        pp = cnt/sum(cnt); pp = pp(pp > 0); H = -sum(pp.*log2(pp));
        v = g - mean(g); ac = zeros(1, 20); for L = 1:20, ac(L) = sum(v(1:end-L).*v(1+L:end))/sum(v.^2); end
        W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
        b50 = zeros(1,4); bw = b50;
        for h = 1:4
            Hw = watermark_embedding(hosts{h}, W, KS, P);
            M = image_quality_metrics(W, watermark_extraction(robustness_attacks(Hw, 'jpeg', 50), KS, P), 'bits'); b50(h) = M.ber;
            M = image_quality_metrics(W, watermark_extraction(Hw, key_schedule([KEY 'x'], P), P), 'bits'); bw(h) = M.ber;
        end
        E7(end+1) = struct('generator', gen{1}, 'chi2p', chip, 'entropy', H, 'acmax', max(abs(ac)), 'berJpeg50', mean(b50), 'berWrongKey', mean(bw), 'tGen', tg); %#ok<SAGROW>
    end
    save(ck('E7'), 'E7');
end
fid = fopen(fullfile(rd, 'E7_generator_ablation.csv'), 'w');
fprintf(fid, 'generator,chi2_p,entropy_bits,max_abs_AC_lag1to20,BER_jpeg50,BER_wrong_key,t_generate_2^18_s\n');
for i = 1:numel(E7), e = E7(i); fprintf(fid, '%s,%.4g,%.5f,%.5f,%.5f,%.5f,%.3f\n', e.generator, e.chi2p, e.entropy, e.acmax, e.berJpeg50, e.berWrongKey, e.tGen); end
fclose(fid);

%% E8 chaos figures: time series and sensitivity -----------------------------------------------
if ~exist(ck('E8'), 'file')
    fprintf('E8 chaos figures\n');
    e = 0.45; n = 60; x0 = [0.3141592653; 0.2718281828; 0.5772156649];
    X = zeros(n, 3); Y = X; Z = X; x = x0; y = x0 + [1e-12; 0; 0]; z = x0;
    for k = 1:n
        x = chaotic_system('step', x, e); y = chaotic_system('step', y, e); z = chaotic_system('step', z, e + 1e-12);
        X(k,:) = x.'; Y(k,:) = y.'; Z(k,:) = z.';
    end
    tor = @(a, b) min(abs(a - b), 1 - abs(a - b));
    dIC = sqrt(sum(tor(X, Y).^2, 2)); dP = sqrt(sum(tor(X, Z).^2, 2));
    f = figure('Position', [0 0 1200 380]);
    subplot(1,3,1); plot(1:n, X(:,1), 'b.-', 1:n, Y(:,1), 'r.--'); xlabel('n'); ylabel('x_1');
    legend({'x_0', 'x_0 + 10^{-12}e_1'}, 'Location', 'southoutside'); title('Time series, \epsilon = 0.45');
    subplot(1,3,2); semilogy(1:n, max(dIC, 1e-17), 'b-', 1:n, min(1e-12*exp(1.177*(1:n)), 1), 'k--'); ylim([1e-13 2]);
    xlabel('n'); ylabel('torus distance'); legend({'measured', '10^{-12} e^{\lambda_1 n}'}, 'Location', 'southeast');
    title('Initial-condition sensitivity');
    subplot(1,3,3); semilogy(1:n, max(dP, 1e-17), 'r-'); ylim([1e-14 2]); xlabel('n'); ylabel('torus distance');
    title('Parameter sensitivity, \Delta\epsilon = 10^{-12}');
    print(f, fullfile(fd, 'E8_sensitivity.png'), '-dpng', '-r300'); close(f);
    figsE8 = true; save(ck('E8'), 'figsE8');
end


%% E9 literature baselines on all hosts (same 4096-bit binary logo) ---------------
%   proposed binary preset vs Chen & Wornell (2001) DM-QIM (blind, Delta = 60,
%   matched PSNR) vs Dong et al. (2024) DWT-HD-SVD (non-blind, as published).
Pb = default_parameters('binary'); Wb = watermark_preprocessing(logo, Pb); A = attack_suite();
E9 = struct([]);
for h = 1:numel(hosts)
    f = ck(['E9_' names{h}]);
    if exist(f, 'file'), load(f); else
        fprintf('E9 %s\n', names{h});
        T9 = struct([]);
        for meth = {'dmqim', 'dong2024'}
            e = struct('method', meth{1}, 'host', names{h});
            if strcmp(meth{1}, 'dmqim'), [Hw, info] = baseline_dm_qim('embed', hosts{h}, Wb, KEY, 60); side = [];
            else, [Hw, side] = baseline_dong2024('embed', hosts{h}, Wb, 1); info.clipped = NaN; end
            Q = image_quality_metrics(hosts{h}, Hw); e.psnr = Q.psnr; e.ssim = Q.ssim; e.clipped = info.clipped;
            e.ber = zeros(1, size(A,1)); e.nc = e.ber;
            for a = 1:size(A, 1)
                Ha = robustness_attacks(Hw, A{a,1}, A{a,2}, 7 + a);
                if strcmp(meth{1}, 'dmqim'), Wr = baseline_dm_qim('extract', Ha, KEY, 60);
                else, Wr = baseline_dong2024('extract', Ha, side); end
                M = image_quality_metrics(Wb, Wr, 'bits'); e.ber(a) = M.ber; e.nc(a) = M.nc;
            end
            if isempty(T9), T9 = e; else, T9(end+1) = e; end %#ok<AGROW>
        end
        save(f, 'T9');
    end
    if isempty(E9), E9 = T9; else, E9 = [E9 T9]; end %#ok<AGROW>
end
fid = fopen(fullfile(rd, 'E9_literature_baselines.csv'), 'w');
fprintf(fid, 'attack,binary_BER_mean,binary_BER_std,dmqim_BER_mean,dmqim_BER_std,dong2024_BER_mean,dong2024_BER_std\n');
selB = E1(strcmp({E1.method}, 'binary'));
for a = 1:size(A, 1)
    b0 = arrayfun(@(e) e.ber(a), selB);
    b1 = arrayfun(@(e) e.ber(a), E9(strcmp({E9.method}, 'dmqim')));
    b2 = arrayfun(@(e) e.ber(a), E9(strcmp({E9.method}, 'dong2024')));
    fprintf(fid, '"%s",%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n', selB(1).attack{a}, mean(b0), std(b0), mean(b1), std(b1), mean(b2), std(b2));
end
fclose(fid);
fid = fopen(fullfile(rd, 'E9_baseline_quality.csv'), 'w');
fprintf(fid, 'method,PSNR_mean,PSNR_std,PSNR_min,PSNR_max,SSIM_mean,extraction\n');
fprintf(fid, 'binary (proposed),%.3f,%.3f,%.3f,%.3f,%.5f,blind\n', mean([selB.psnr]), std([selB.psnr]), min([selB.psnr]), max([selB.psnr]), mean([selB.ssim]));
for mm = {'dmqim', 'dong2024'}
    sel = E9(strcmp({E9.method}, mm{1}));
    if strcmp(mm{1}, 'dmqim'), ex = 'blind'; else, ex = 'non-blind (U_w, V_w, S_H)'; end
    fprintf(fid, '%s,%.3f,%.3f,%.3f,%.3f,%.5f,%s\n', mm{1}, mean([sel.psnr]), std([sel.psnr]), min([sel.psnr]), max([sel.psnr]), mean([sel.ssim]), ex);
end
fclose(fid);

save(fullfile(rd, 'experiment_results.mat'), 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'E9', '-v7');
fprintf('Experiments done. Results in %s\n', rd);
