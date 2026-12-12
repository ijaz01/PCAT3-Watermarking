function P = default_parameters(preset)
%DEFAULT_PARAMETERS  Public parameters of the PCAT3-keyed blind STDM-QIM scheme.
%   P = DEFAULT_PARAMETERS()          approved design: 3 MSB colour planes ('colour')
%   P = DEFAULT_PARAMETERS('colour')  same
%   P = DEFAULT_PARAMETERS('binary')  robust variant: 1 binary plane (logo luma >= 128)
%
%   The band Omega and the step Delta were chosen by a sweep (see the paper,
%   Section 8): zig-zag positions 2-7 resist JPEG, filtering and scaling
%   better than 2-22 and 11-31 at the same PSNR (PSNR depends on Delta and B
%   only, Theorem 7).
%     'colour': B = 3, Delta = 40  -> PSNR about 40.2 dB (Peppers)
%     'binary': B = 1, Delta = 60  -> PSNR about 41.4 dB (Peppers)
%   Both satisfy Delta > 16 (exact no-attack recovery, Theorem 6).
%
%   MATLAB R2021a / GNU Octave >= 6. No toolboxes.

if nargin < 1 || isempty(preset), preset = 'colour'; end

% --- chaotic generator (Definition 2) -----------------------------------
P.epsRange   = [0.30 0.60];   % inside the proven Anosov range eps < 0.628 (Theorem 1)
P.nTransient = 1000;          % iterations discarded after seeding
P.tau        = 3;             % one iterate in tau is sampled (3 coordinates each)

% --- image geometry -------------------------------------------------------
P.hostSize   = [512 512];     % M x N; multiples of the block size
P.block      = 8;             % JPEG-aligned block size
P.grid       = P.hostSize/P.block;   % watermark grid 64 x 64, one cell per block
P.rounds     = 2;             % RCWCP rounds: necessary (Prop. 5), sufficient (Thm 4)

% --- STDM-QIM (Definition 5) ---------------------------------------------
P.zigzagRange = 2:7;          % low band, DC excluded (band ablation, Section 8)
P.L          = numel(P.zigzagRange);  % 6 coefficients per block
switch lower(preset)
    case 'colour'
        P.planes = 3; P.B = 3; P.Delta = 40; P.payload = 'msb3';
    case 'binary'
        P.planes = 1; P.B = 1; P.Delta = 60; P.payload = 'luma1';
    otherwise
        error('default_parameters:preset', 'Unknown preset "%s".', preset);
end
P.preset = lower(preset);

% --- colour transform (ITU-R BT.601 luma weights) -------------------------
P.lumaW      = [0.299 0.587 0.114];

% --- experiment reproducibility ---------------------------------------------
P.seed       = 20261202;      % seed for attack noise (not used by the scheme)

if mod(P.L, P.B) ~= 0
    error('default_parameters:L', 'L must be a multiple of B (disjoint equal supports).');
end
if any(mod(P.hostSize, P.block))
    error('default_parameters:size', 'Host size must be a multiple of the block size.');
end
end
