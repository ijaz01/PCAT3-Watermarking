%MAIN_CHAOS_WATERMARKING  Complete pipeline: chaos analysis, embedding, attacks,
%security, complexity and robustness of both presets.
%
%   Run from this folder in MATLAB R2021a (or GNU Octave >= 6):
%       >> Main_Chaos_Watermarking
%   Inputs : images/*.png hosts (512x512 RGB) and the logo given in LOGOFILE.
%   Outputs: results/*.csv, results/main_results.mat, figures/*.png (300 dpi).
%   The run is resumable: every stage stores a checkpoint results/ck_*.mat and
%   is skipped when its checkpoint exists (delete results/ck_*.mat to recompute).
%   No toolboxes are required.

clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, 'Functions'));
figdir = fullfile(here, 'figures'); resdir = fullfile(here, 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end
if exist('OCTAVE_VERSION', 'builtin') ~= 0, graphics_toolkit('gnuplot'); end
set(0, 'defaultfigurevisible', 'off');

KEY      = 'QAU-watermark-demo-key-2026';      % demonstration key (replace for real use)
LOGOFILE = fullfile(here, 'images', 'qau_logo.png');
HOSTS    = {'peppers', 'baboon', 'airplane', 'sailboat'};
PRESETS  = {'colour', 'binary'};
ck = @(name) fullfile(resdir, ['ck_' name '.mat']);

logo = imread(LOGOFILE);
hosts = cell(1, numel(HOSTS));
for h = 1:numel(HOSTS)
    f = fullfile(here, 'images', [HOSTS{h} '.png']);
    if ~exist(f, 'file'), error('Missing %s: download the USC-SIPI test images first (see README.md).', f); end
    hosts{h} = imread(f);
    if size(hosts{h}, 3) == 1, hosts{h} = repmat(hosts{h}, [1 1 3]); end
end

%% 1. Self-tests ------------------------------------------------------------------
if ~exist(ck('1_tests'), 'file')
    fprintf('=== 1. Unit tests\n');
    if ~run_unit_tests(), error('Unit tests failed: stop.'); end
    testsPassed = true; save(ck('1_tests'), 'testsPassed');
end

%% 2. Chaotic system analysis ---------------------------------------------------------
if exist(ck('2_chaos'), 'file')
    load(ck('2_chaos'));
else
    fprintf('=== 2. PCAT3 analysis\n');
    [Lnom, Lhist, bnd] = lyapunov_exponents(0.45, 1e5, 1000);
    BIF = bifurcation_analysis(linspace(0, 1.2, 31), 10000, 300, fullfile(figdir, 'fig_pcat3_spectrum.png'));
    phase_portrait(0.45, 20000, fullfile(figdir, 'fig_pcat3_phase.png'));
    SEQ = chaotic_sequence_analysis(KEY, default_parameters('colour'), fullfile(figdir, 'fig_sequence_stats.png'));
    f = figure('Position', [0 0 600 400]); plot(Lhist); xlabel('checkpoint (x500 iterations)'); ylabel('\lambda_i estimate');
    title('Convergence of the PCAT3 Lyapunov spectrum, \epsilon = 0.45'); legend({'\lambda_1','\lambda_2','\lambda_3'});
    print(f, fullfile(figdir, 'fig_pcat3_le_convergence.png'), '-dpng', '-r300'); close(f);
    save(ck('2_chaos'), 'Lnom', 'Lhist', 'bnd', 'BIF', 'SEQ');
end
fprintf('LE at eps = 0.45: %s ; proven lower bound %.4f, upper %.4f, eps0 = %.4f\n', mat2str(Lnom.', 4), bnd.lower, bnd.upper, bnd.eps0);
fprintf('stream: chi2 p = %.3f, H = %.4f bits, max|AC| = %.4f, key-flip sample diff %.4f, bit diff %.4f\n', ...
    SEQ.chi2p, SEQ.entropy, SEQ.acmax, SEQ.keySens.sampleDiff, SEQ.keySens.bitDiff);
for i = 1:numel(SEQ.nist)
    if SEQ.nist(i).pass, s = 'PASS'; else, s = 'FAIL'; end
    fprintf('  NIST %-20s p = %-22s %s\n', SEQ.nist(i).name, mat2str(SEQ.nist(i).p, 4), s);
end
fprintf('cycle lengths (k = %s bits/coord): %s\n', mat2str(SEQ.cycleBits), mat2str(SEQ.cycles));
fprintf('reference stream hash (first 1e5 samples): %s\n', SEQ.refHash);

%% 3. Comparison under the attack suite, one checkpoint per host ------------------
CMP = struct([]);
for h = 1:numel(HOSTS)
    if exist(ck(['3_cmp_' HOSTS{h}]), 'file')
        load(ck(['3_cmp_' HOSTS{h}]));
    else
        fprintf('=== 3. Comparison on %s\n', HOSTS{h});
        Th = comparison_analysis(hosts(h), HOSTS(h), logo, KEY, PRESETS, 7);
        save(ck(['3_cmp_' HOSTS{h}]), 'Th');
    end
    if isempty(CMP), CMP = Th; else, CMP = [CMP Th]; end %#ok<AGROW>
end

%% 4. Security analysis, one checkpoint per preset and host --------------------------
SEC = struct([]);
for pr = 1:numel(PRESETS)
    P = default_parameters(PRESETS{pr}); W = watermark_preprocessing(logo, P);
    for h = 1:numel(hosts)
        name = ['4_sec_' PRESETS{pr} '_' HOSTS{h}];
        if exist(ck(name), 'file')
            load(ck(name));
        else
            Hw = watermark_embedding(hosts{h}, W, KEY, P);
            s = security_analysis(hosts{h}, Hw, W, KEY, P); s.host = HOSTS{h}; s.preset = PRESETS{pr};
            save(ck(name), 's');
        end
        if isempty(SEC), SEC = s; else, SEC(end+1) = s; end %#ok<SAGROW>
        fprintf('  %-6s %-9s correct %.4f | 1-bit key %.4f | wrong embed %.4f | wrong perm %.4f | random keys mean %.4f [%.4f, %.4f]\n', ...
            PRESETS{pr}, HOSTS{h}, s.correct.ber, s.oneBitKey.ber, s.wrongEmbed.ber, s.wrongPerm.ber, s.randomKeys);
    end
end

%% 5. Computational complexity --------------------------------------------------------
if exist(ck('5_cpx'), 'file')
    load(ck('5_cpx'));
else
    fprintf('=== 5. Timing\n');
    CPX = computational_complexity(hosts{1}, logo, KEY, 5, 'colour');
    save(ck('5_cpx'), 'CPX');
end
fprintf('  %s: key schedule %.3f s, embed %.3f s, extract %.3f s, %d generator samples\n', CPX.platform, CPX.keySchedule, CPX.embed, CPX.extract, CPX.samples);
disp(array2table_safe(CPX.scaling, {'N', 'embed_s', 'extract_s'}));

%% 6. Figures of images and recovered watermarks ---------------------------------------
if ~exist(ck('6_figs'), 'file')
    fprintf('=== 6. Figures\n');
    for pr = 1:numel(PRESETS)
        P = default_parameters(PRESETS{pr}); W = watermark_preprocessing(logo, P); KS = key_schedule(KEY, P);
        f = figure('Position', [0 0 1400 700]);
        for h = 1:numel(hosts)
            Hw = watermark_embedding(hosts{h}, W, KS, P); Q = image_quality_metrics(hosts{h}, Hw);
            subplot(2, numel(hosts), h); image(hosts{h}); axis image off; title(HOSTS{h});
            subplot(2, numel(hosts), numel(hosts)+h); image(Hw); axis image off;
            title(sprintf('%.2f dB, SSIM %.4f', Q.psnr, Q.ssim));
        end
        print(f, fullfile(figdir, ['fig_hosts_watermarked_' PRESETS{pr} '.png']), '-dpng', '-r300'); close(f);
        Hw = watermark_embedding(hosts{1}, W, KS, P);
        show = {'none', []; 'jpeg', 50; 'gaussian', 0.001; 'saltpepper', 0.01; 'median', 3; 'crop', [0.25 1]; 'scale', 0.5; 'rotate', 1};
        f = figure('Position', [0 0 1600 420]);
        for a = 1:size(show, 1)
            [Ha, desc] = robustness_attacks(Hw, show{a,1}, show{a,2}, 3);
            Wr = watermark_extraction(Ha, KS, P); M = image_quality_metrics(W, Wr, 'bits');
            subplot(2, size(show,1), a); image(Ha); axis image off; title(desc, 'FontSize', 7);
            subplot(2, size(show,1), size(show,1)+a); image(planes_to_rgb(Wr)); axis image off;
            title(sprintf('BER %.3f  NC %.3f', M.ber, M.nc), 'FontSize', 7);
        end
        print(f, fullfile(figdir, ['fig_attacks_recovered_' PRESETS{pr} '.png']), '-dpng', '-r300'); close(f);
        f = figure('Position', [0 0 900 300]);
        subplot(1,3,1); image(logo); axis image off; title('logo (128x128)');
        subplot(1,3,2); image(planes_to_rgb(W)); axis image off; title('embedded planes (64x64)');
        subplot(1,3,3); image(planes_to_rgb(apply_planes(W, KS))); axis image off; title('after keyed RCWCP');
        print(f, fullfile(figdir, ['fig_watermark_permutation_' PRESETS{pr} '.png']), '-dpng', '-r300'); close(f);
    end
    figsDone = true; save(ck('6_figs'), 'figsDone');
end

%% 7. Save -------------------------------------------------------------------------------
save(fullfile(resdir, 'main_results.mat'), 'Lnom', 'bnd', 'BIF', 'SEQ', 'CMP', 'SEC', 'CPX', '-v7');
fid = fopen(fullfile(resdir, 'robustness.csv'), 'w');
fprintf(fid, 'method,host,attack,attack_psnr_dB,BER,NC\n');
for i = 1:numel(CMP)
    for a = 1:numel(CMP(i).attack)
        fprintf(fid, '%s,%s,"%s",%.2f,%.5f,%.5f\n', CMP(i).method, CMP(i).host, CMP(i).attack{a}, CMP(i).attackPSNR(a), CMP(i).ber(a), CMP(i).nc(a));
    end
end
fclose(fid);
fid = fopen(fullfile(resdir, 'imperceptibility.csv'), 'w');
fprintf(fid, 'method,host,payload_bits,PSNR_dB,SSIM,clipped_samples,t_embed_s,t_extract_s\n');
for i = 1:numel(CMP)
    fprintf(fid, '%s,%s,%d,%.3f,%.5f,%d,%.4f,%.4f\n', CMP(i).method, CMP(i).host, CMP(i).payloadBits, CMP(i).psnr, CMP(i).ssim, CMP(i).clipped, CMP(i).tEmbed, CMP(i).tExtract);
end
fclose(fid);
fid = fopen(fullfile(resdir, 'security.csv'), 'w');
fprintf(fid, 'preset,host,BER_correct,BER_1bit_key,BER_wrong_embed,BER_wrong_perm,BER_random_mean,BER_random_min,BER_random_max,hist_L1,entropy_host,entropy_wm,corrH_host,corrH_wm,wm_adjcorr_before,wm_adjcorr_after\n');
for i = 1:numel(SEC)
    s = SEC(i);
    fprintf(fid, '%s,%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f,%.5f,%.5f,%.4f,%.4f\n', s.preset, s.host, s.correct.ber, s.oneBitKey.ber, ...
        s.wrongEmbed.ber, s.wrongPerm.ber, s.randomKeys, s.histDist, s.entropy, s.corr(1,1), s.corr(2,1), s.wmCorr);
end
fclose(fid);
fprintf('Done. Results in %s, figures in %s\n', resdir, figdir);
