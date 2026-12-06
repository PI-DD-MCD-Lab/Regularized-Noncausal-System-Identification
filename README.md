# Regularized non-causal system identification

MATLAB code for estimating the two-sided impulse response of the inverse of a non-minimum-phase plant. The example uses the fixed plant from data bank D1 in Section 4 of the paper. Its output serves as the input to the inverse model, and its noisy excitation serves as the output. The non-causal simulation-induced (NCSI) kernels allow the regularized estimate to capture correlations between the causal and anti-causal parts of the impulse response.

**Paper.** Xiaozhu Fang and Tianshi Chen, “On kernel design for regularized non-causal system identification,” *Automatica*, 159, 111335 (2024). [Journal article](https://doi.org/10.1016/j.automatica.2023.111335) · [Open preprint](https://arxiv.org/abs/2307.13999v1)

## Estimate one impulse response

Set the repository folder as the MATLAB current folder. The estimator uses System Identification Toolbox (`iddata`, `idpoly`), Optimization Toolbox (`fmincon`), and Global Optimization Toolbox (`MultiStart`). The full simulation also uses Control System Toolbox (`tf`, `impulse`).

This example uses 300 samples from the first bundled record and an NCSI-TC kernel. The result is an 11-coefficient impulse response ordered from lag −5 to lag 5, with the zero-lag coefficient at `model.B(le + 1)`.

```matlab
rng(1, 'twister')
bank = load('databank_white_N2000_repi10.mat', 'Datayu');
record = bank.Datayu{1};
le = 5;
ri = 5;
[model, info] = rfir_eb_ncausal_gs(record(1:300), [le ri], ...
    'NCSI-TC', {'hp', zeros(6,1)});

stem(-le:ri, model.B)
xlabel('Lag (samples)')
ylabel('Estimated inverse impulse response')
```

## Run the D1 comparison

[`Sim1_main.m`](Sim1_main.m) uses the plant in Eq. (22), called `G` in the script and $P$ in the paper. For each of ten records it estimates 301 coefficients at lags $-150,\ldots,150$, first with 2,000 samples and then with the first 600 samples of the same record. The signal-to-noise power ratio is 10. The paper reports 1,000 records per data bank and also evaluates tracking error and data banks D2–D4.

To run the comparison with the bundled records, make the following changes in a local copy.

1. In `Sim1_main.m`, replace the active call to `data_generation_unstable_randsnr` with the assignment below. Running the generator at its default settings replaces the bundled MAT-file with new random records.

   ```matlab
   return_file_name = 'databank_white_N2000_repi10.mat';
   ```

2. In the same script, insert `load(data_path, 'Datayu');` immediately before `DATA=Datayu;` so the result file includes the data.
3. [`krls.m`](krls.m) calls a two-argument `gof` helper. To supply it, save the following as `gof.m` in the working folder. It computes the impulse-response FIT (%) defined in Section 4.2.

   ```matlab
   function fit = gof(reference, estimate)
       g = reference(:);
       fit = 100 * (1 - norm(g - estimate(:)) / norm(g - mean(g)));
   end
   ```

Run `Sim1_main` from the MATLAB command window. In MATLAB R2020b, `krls` may issue conversion warnings for the stored `System` objects when loading the data bank. The estimator reads its input/output records from `Datayu`.

The script writes one `Blanken2020_white_input_*.mat` result file per sample size. In `FIT`, columns index records and rows follow the order below. Each `EstSys_EB{ite}` contains the corresponding coefficient vectors, one per row.

| Row | MATLAB identifier | Method in the paper |
| --- | --- | --- |
| 1 | `NC-TC` | Non-causal tuned/correlated baseline, Eq. (5) |
| 2 | `NCDB-TC` | Block-diagonal TC baseline, labeled NCBD-TC |
| 3 | `NCSI-TC` | Tuned/correlated NCSI kernel, Eq. (19) |
| 4 | `NCDB-DC` | Block-diagonal DC baseline, labeled NCBD-DC |
| 5 | `NCSI-DC` | Diagonal/correlated NCSI kernel, Eq. (18) |
| 6 | `NCSI-FO` | First-order NCSI kernel, Eq. (16) |
| 7 | `LS` | Unregularized least squares |

At 600 samples, trimming the record boundaries leaves 300 regression equations for 301 coefficients. The script skips LS and stores `NaN` in its row. For the six regularized fits, `DOF` contains the effective degrees of freedom, `OBJ` the optimization objectives, and `HPI` and `HP` the initial and fitted hyperparameters.

Two implementation details matter when comparing results with the paper. The estimator uses three `MultiStart` starts per kernel hyperparameter and refines the result with `fminsearch`. Section 4.2 reports ten starts per hyperparameter. For `NCDB-DC`, the code also includes covariance between lag zero and positive lags, whereas Eq. (21) in the preprint treats lag zero as a separate block.

## Source files and data

| Files | Role |
| --- | --- |
| [`databank_white_N2000_repi10.mat`](databank_white_N2000_repi10.mat) | Ten 2,000-sample input/output records in `Datayu`. The file also stores the forward plants (`System`), added noise (`Noise`), and power ratios (`Snr`). |
| [`data_generation_unstable_randsnr.m`](data_generation_unstable_randsnr.m) | Generates inverse-identification records by simulating the forward plant. |
| [`data_generation_unstable_randsnr2.m`](data_generation_unstable_randsnr2.m) | Alternative generator that simulates a supplied two-sided FIR coefficient vector directly. |
| [`rfir_eb_ncausal_gs.m`](rfir_eb_ncausal_gs.m), [`rfir_ls.m`](rfir_ls.m) | Empirical Bayes regularized FIR estimator and least-squares baseline. |
| [`tc_kernel_SI_bs.m`](tc_kernel_SI_bs.m), [`tc_kernel_SI_delta.m`](tc_kernel_SI_delta.m) | Covariance contributions used to assemble the NCSI kernel matrices. |
| [`tc_kernel_blanken.m`](tc_kernel_blanken.m), [`tc_kernel_DIB_TC.m`](tc_kernel_DIB_TC.m), [`tc_kernel_DIB_DC.m`](tc_kernel_DIB_DC.m) | Kernel matrices for the NC-TC and block-diagonal baselines. |
