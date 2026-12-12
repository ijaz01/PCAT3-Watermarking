function T = comparison_analysis(hosts, names, logo, key, presets, seed)
%COMPARISON_ANALYSIS  Fidelity and robustness of the proposed presets under the attack suite.
%   T = COMPARISON_ANALYSIS(HOSTS, NAMES, LOGO, KEY, PRESETS, SEED)
%     HOSTS   cell array of uint8 RGB hosts;  NAMES their names
%     PRESETS cell array of DEFAULT_PARAMETERS presets, e.g. {'colour','binary'}
%   Returns a struct array, one entry per (preset, host):
%     .method, .host, .psnr, .ssim, .clipped, .tEmbed, .tExtract, .payloadBits
%     .attack{i}, .ber(i), .nc(i)   for every attack of ATTACK_SUITE
if nargin < 6, seed = 1; end
A = attack_suite(); T = struct([]);
methods = presets(:).';
for m = 1:numel(methods)
    meth = methods{m};
    P = default_parameters(meth);
    W = watermark_preprocessing(logo, P); KS = key_schedule(key, P);
    for h = 1:numel(hosts)
        H = hosts{h}; e = struct();
        e.method = meth; e.host = names{h};
        [Hw, ie] = watermark_embedding(H, W, KS, P);
        e.payloadBits = numel(W);
        Q = image_quality_metrics(H, Hw);
        e.psnr = Q.psnr; e.ssim = Q.ssim; e.clipped = ie.clipped; e.tEmbed = ie.time;
        e.attack = cell(1, size(A,1)); e.ber = zeros(1, size(A,1)); e.nc = e.ber; e.attackPSNR = e.ber;
        for a = 1:size(A, 1)
            [Ha, desc] = robustness_attacks(Hw, A{a,1}, A{a,2}, seed + a);
            t0 = tic;
            Wr = watermark_extraction(Ha, KS, P); M = image_quality_metrics(W, Wr, 'bits');
            if a == 1, e.tExtract = toc(t0); end
            e.attack{a} = desc; e.ber(a) = M.ber; e.nc(a) = M.nc;
            Qa = image_quality_metrics(Hw, Ha); e.attackPSNR(a) = Qa.psnr;
        end
        if isempty(T), T = e; else, T(end+1) = e; end %#ok<AGROW>
        fprintf('  %-8s %-9s PSNR %.2f dB  SSIM %.4f  mean BER %.4f\n', meth, names{h}, e.psnr, e.ssim, mean(e.ber));
    end
end
end
