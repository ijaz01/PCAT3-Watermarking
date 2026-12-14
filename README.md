# PCAT3-keyed blind colour image watermarking (MATLAB)

MATLAB implementation of the paper

> **Chaos-Keyed Blind Colour Image Watermarking with Provable Permutation and Recovery Guarantees**
> [Author names], [Journal, year, DOI to be added after publication]

The scheme keys a two-round row/column cyclic-shift permutation (RCWCP) and a
spread-transform dither modulation (STDM-QIM) embedding in the luminance DCT
with PCAT3, a polynomially perturbed hyperbolic automorphism of the 3-torus.
Extraction is blind: it needs only the key and the public parameters.

No toolboxes are needed. The code is written for MATLAB R2021a and was tested in
GNU Octave 8.4.

## Quick start

```matlab
>> run_unit_tests            % 16 self-tests, about 1 minute
>> Main_Chaos_Watermarking   % chaos analysis, robustness, security, timing, figures
>> Paper_Experiments         % all experiments of the paper on 28 hosts (several hours)
```

Minimal use:

```matlab
addpath Functions
P    = default_parameters('binary');        % or 'colour'
logo = imread('images/qau_logo.png');
H    = imread('images/kodak/kodim01.png');
W    = watermark_preprocessing(logo, P);
key  = 'my secret key';
Hw   = watermark_embedding(H, W, key, P);
What = watermark_extraction(Hw, key, P);     % blind: key + parameters only
M    = image_quality_metrics(W, What, 'bits') % BER, NC
```

## Presets

| Preset | Payload | B (bits/block) | Delta | Mean PSNR (28 hosts) |
|---|---|---|---|---|
| `colour` | MSB of R, G, B of the 64x64 logo, 12 288 bits | 3 | 40 | 40.20 dB |
| `binary` | luma of the 64x64 logo >= 128, 4096 bits | 1 | 60 | 41.45 dB |

Both presets use the zig-zag band 2-7 of each 8x8 luma DCT block, two RCWCP
rounds and a perturbation parameter eps in [0.30, 0.60], inside the proven
Anosov range eps < 0.628.

## Images

* `images/kodak/kodim01.png` ... `kodim24.png`: the 24 Kodak images, centre-cropped
  from 768x512 to 512x512.
* `images/qau_logo.png`: the 128x128 colour watermark logo.
* **USC-SIPI images (not included).** `Main_Chaos_Watermarking` and
  `Paper_Experiments` also use four images from the USC-SIPI database,
  Miscellaneous volume (https://sipi.usc.edu/database/): 4.2.07 Peppers,
  4.2.03 Mandrill, 4.2.05 Airplane (F-16) and 4.2.06 Sailboat on lake.
  Download them, convert them from TIFF to PNG without any other change, and save
  them as `images/peppers.png`, `images/baboon.png`, `images/airplane.png` and
  `images/sailboat.png`. `run_unit_tests` uses Peppers if it is present and
  `kodim01.png` otherwise.

## Files

| File | Role (paper reference) |
|---|---|
| `Main_Chaos_Watermarking.m` | main pipeline; resumable through checkpoints in `results/` |
| `Paper_Experiments.m` | experiments E1-E9 of Section 8 (28 hosts, theory vs. measurement, ablations, baselines) |
| `run_unit_tests.m` | self-tests of Propositions 1, 2 and 4, Theorems 2, 6, 7 and 9, and Lemma 4 |
| `Functions/default_parameters.m` | public parameters of both presets |
| `Functions/chaotic_system.m` | PCAT3 step, inverse and Jacobian (Definition 1, Proposition 1, Lemma 2) |
| `Functions/chaotic_sequence_generator.m` | key derivation and keyed stream (Definition 2) |
| `Functions/sha256_hex.m` | SHA-256 (Java in MATLAB, `hash` in Octave) |
| `Functions/key_schedule.m` | all key material: permutations, directions, dithers |
| `Functions/generate_permutation.m`, `inverse_permutation.m`, `apply_permutation.m` | R-round RCWCP and its inverse (Definition 3, Theorem 2) |
| `Functions/row_cyclic_permutation.m`, `column_cyclic_permutation.m` | the shears R_s and C_t |
| `Functions/watermark_preprocessing.m` | watermark planes (Definition 4) |
| `Functions/watermark_embedding.m` | STDM-QIM embedding (Definition 5) |
| `Functions/watermark_extraction.m` | blind decoder and inverse RCWCP (Definition 6) |
| `Functions/image_quality_metrics.m` | MSE, PSNR, SSIM, BER, NC |
| `Functions/robustness_attacks.m`, `attack_suite.m` | the 31 fixed attacks of Table III |
| `Functions/lyapunov_exponents.m`, `bifurcation_analysis.m`, `phase_portrait.m` | PCAT3 dynamics and the bounds of Corollary 1 |
| `Functions/chaotic_sequence_analysis.m`, `nist_tests.m` | stream statistics, NIST SP 800-22 tests, finite-precision cycles, reference hash |
| `Functions/security_analysis.m` | key sensitivity and wrong-key extraction |
| `Functions/computational_complexity.m` | timing |
| `Functions/baseline_dm_qim.m`, `baseline_dong2024.m` | re-implemented literature baselines |
| `Functions/dct8_matrix.m`, `zigzag8.m`, `resize_bilinear.m`, `set_seed.m`, ... | helpers that replace toolbox functions |

## Reproducibility check

`Main_Chaos_Watermarking` prints the SHA-256 hash of the first 10^5 generator
samples for the demonstration key `QAU-watermark-demo-key-2026`. The reference
value, from GNU Octave 8.4, is

```
09dac33b237b8d0191fa4eb50093a008bc9547c736a158f3317682b85bd8b1e9
```

The same hash on another platform confirms that the generator is bit-identical
there (Proposition 4). Noise attacks use the platform's random number generator
and JPEG encoders differ between platforms, so those results can differ slightly.

## Known limitations

See Section 9 of the paper: clipping on saturated images, no synchronisation for
geometric attacks, and weakness under strong filtering.

## Citation

Please cite the paper above if you use this code. A BibTeX entry will be added
after publication.

## License

This project is licensed under the MIT License - see the LICENSE file for details.
