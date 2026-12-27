# Empirical Validation for Orbit-Consistent Filtering on Reduced-Round ZIP-AES

This repository provides the C source code used to reproduce the 64-bit small-scale AES experiments in **Section 5** of our paper:

> **Orbit-Consistent Filtering for Differential Attacks on Reduced-Round ZIP-AES**  
> Niloy Das, Suchandan Ghosh, Sandip Kumar Mondal, Santanu Sarkar, Avishek Adhikari, and Willi Meier.

All experiments instantiate a 64-bit small-scale variant of `ZIP-AES` (`4 × 4` nibbles over $\mathbb{F}_{2^4}$), preserving the column-major structure, MDS MixColumns transformation, input subspace $\mathscr{L}$, and $MC_\Delta$ conditions of the full-scale 128-bit attacks.

---

## Repository Structure

| File | Paper Reference | Description |
| :--- | :--- | :--- |
| `utility_function.h` | Sec. 5 (shared) | Core 64-bit small-scale AES implementation ($\mathbb{F}_{2^4}$ arithmetic, S-box, ShiftRows, MixColumns, key schedule), `zip_aes()` wrapper, and DDT builder. |
| `compute_kappa_self.c` | Sec. 5.1.1, Table 3 | Exhaustively computes the exact DDT-weighted multiplicity factor $\kappa_{\text{toy}} \approx 2.455879 \approx 2^{1.296}$ over all non-zero differences in $\mathscr{L}$ and $MC_\Delta^l$ for our small-scale `ZIP-AES_{2,2}` attack. |
| `zip_aes_self.c` | Sec. 5.1.3, Table 3 | OpenMP-parallelized end-to-end simulation of the orbit-based `ZIP-AES_{2,2}` attack: affine-space generation, 4-class orbit-consistent filtering, partial key generation, and the Two-Pair Group-Sieve. |
| `compute_kappa.c` | Sec. 5.2 | Exhaustively computes the exact DDT-weighted multiplicity factor $\kappa_{\text{toy}} \approx 2.1427256 \approx 2^{1.099447}$ for the small-scale model of the prior differential attack by Nageler et al. [6]. |
| `sucess_rate_tosc26.c` | Sec. 5.2, Table 4 | Runs 1,000 independent trials on the small-scale model of [6] ($|\mathscr{L}| = 2^{12}$) to compare empirical success rates against the pair-independence and orbit-based models. |

---

## Prerequisites

- A C compiler with C99/C11 support (e.g., `gcc`)
- **OpenMP** support (required only for `zip_aes_self.c`)
- Standard math library (`-lm`)

---

## Compilation & Usage

### 1. DDT-Weighted Multiplicity for Our Attack (`compute_kappa_self.c`)

Computes the exact valid S-box assignment count and $\kappa_{\text{toy}}$ for all four $MC_\Delta^l$ classes.

```bash
gcc -O3 compute_kappa_self.c -lm -o compute_kappa_self
./compute_kappa_self
```

### 2. End-to-End Orbit-Based Attack & Group-Sieve (`zip_aes_self.c`)

Executes the full small-scale `ZIP-AES_{2,2}` pipeline across multiple runs using OpenMP:

```bash
gcc -O3 -fopenmp zip_aes_self.c -lm -o zip_aes_self
./zip_aes_self <total_runs> <num_threads>
```

**Example (matching Table 3 with 10 runs on 8 CPU cores):**

```bash
./zip_aes_self 10 8
```

- **Default:** `./zip_aes_self` runs `2` trials across all available CPU threads.
- **Outputs:**
  - `summary.txt`: Aggregated report with orbit counts, right-orbit execution rate, partial key group sizes, pair-pair intersection averages, and sieve execution rate.
  - `run<id>_orbit_h<1..4>.txt`: Confirmed right orbits per filter class for each run.
  - `run<id>_partialkey.txt`: Partial key candidate groups $L_c^i$ per surviving pair.
  - `run<id>_finalkeys.txt`: Intersected final key candidates (written when $\ge 2$ pairs survive).

> **Note:** Each run processes `STRUCTURES = 2^18` affine spaces of size `L_SIZE = 2^16` ($2^{34}$ evaluations of the 64-bit cipher per run).

### 3. DDT-Weighted Multiplicity for Prior Work [6] (`compute_kappa.c`)

Computes the exact $\kappa_{\text{toy}}$ for the restricted input/output subspaces used in Nageler et al. [6].

```bash
gcc -O3 compute_kappa.c -lm -o compute_kappa
./compute_kappa
```

### 4. Empirical Success-Rate Comparison (`sucess_rate_tosc26.c`)

Runs `N = 1000` independent experiments against the small-scale model of [6]:

```bash
gcc -O3 sucess_rate_tosc26.c -lm -o sucess_rate_tosc26
./sucess_rate_tosc26
```

To reproduce the three rows of **Table 4** ($2^{32}$, $2^{33}$, and $2^{34}$ collected pairs), adjust the `STRUCTURES` macro at the top of `sucess_rate_tosc26.c` and recompile:

| Collected Pairs | Independent Orbits | `STRUCTURES` Setting |
| :---: | :---: | :---: |
| $2^{32}$ | $2^{30}$ | `(1 << 9)` |
| $2^{33}$ | $2^{31}$ | `(1 << 10)` *(default)* |
| $2^{34}$ | $2^{32}$ | `(1 << 11)` |

- **Output:** Prints per-run zero-difference counts and the final empirical success probability over 1,000 trials. Intermediate surviving pairs are written to `survivingpairstosc.txt`.

---

## Citation

If you use this code in your research, please cite the accompanying paper (BibTeX entry to be finalized upon publication).

## License

This code is provided for academic verification and research purposes.