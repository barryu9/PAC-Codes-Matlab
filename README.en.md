# PAC-Codes-Matlab

[中文](README.md)

MATLAB implementations of PAC and polar encoding, code construction, successive cancellation list (SCL) decoding and Fano decoding. The simulation scripts estimate block and bit error rates across signal-to-noise ratios.

## Quick check

Start MATLAB in the repository root. The example decodes three noiseless PAC frames with block length 32, 12 information bits and a four-bit CRC. It was tested on Windows with MATLAB R2025a.

```matlab
addpath(genpath(fullfile(pwd, 'Codes')));
N = 32; K = 12; crc = 4; L = 4;
params = pac_init(N, K, crc, [1 0; 1 1], [1 0 1 1 0 1 1]);
rp = rp_RM_Polar(N, K + crc, 3);
data = [zeros(K,1), ones(K,1), mod((1:K)',2)];
x = pac_encode(params, rp, data);
llr = 30 * (1 - 2*x);
[decoded, counts] = pac_SCL_decoder(params, rp, llr, L);
assert(isequal(decoded, data));
disp(counts)
```

Each column represents a frame. Positive LLRs favor bit 0. The decoder returns a K-by-B information matrix for B frames. The optional second output reports the total number of LLR updates (`counts.P`) and partial-sum combinations (`counts.C`) in this call. Sorting and copy operations are excluded.

## Where to start

| Path | Contents |
|---|---|
| [Codes/PAC Codes](Codes/PAC%20Codes) | Convolutional precoding, PAC encoding, SCL and Fano decoders |
| [Codes/Polar Codes](Codes/Polar%20Codes) | Polar initialization, encoding and SCL decoding |
| [Code constructions](Codes/Public/Code%20Constructions) | GA, BEC, RM-polar and CRC utilities |
| [simulation_PAC.m](simulation_PAC.m) | PAC list decoding |
| [simulation_PAC_fano.m](simulation_PAC_fano.m) | PAC sequential decoding and operation counts |
| [simulation_Polar.m](simulation_Polar.m) | Polar list decoding |
| [PPV Bound](PPV%20Bound) | Finite-blocklength bound examples |

Check the SNR range, block length, frame limits and error targets before starting a full simulation. The default experiments can take a long time. Results are saved locally under `results/`. If you change the block length, review any manual information-set swaps.

## Regression tests

```matlab
addpath('tests');
test_scl_batch
```

The deterministic checks compare batched decoding with independent columns, with and without CRC, and check operation counts and ties at the list cutoff. They require no saved simulation results.
