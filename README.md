# neurocombat_matlab

ComBat and M-ComBat harmonization of multi-site neuroimaging data in MATLAB, with separate
functions to **estimate** the parameters on a training set and **apply** them to new subjects.
Keeping the two steps separate avoids data leakage in machine learning and validation studies.

This is a MATLAB translation, by Emma Tassi, of the modified neuroCombat functions written in
Python by Inês Won Sampaio
([neurocombat_pyClasse](https://github.com/inesws/neurocombat_pyClasse)).

## Original ComBat functions

- The Python function [neuroCombat](https://github.com/Jfortin1/neuroCombat) was written by Nick
  Cullen and extended and maintained by Jean-Philippe Fortin.
- Inês Won Sampaio modified it to apply estimated parameters to new data also when a reference
  batch is used (M-ComBat).
- The helper functions in `combat_model/helper_functions` are copied unchanged from the MATLAB
  code of [ComBatHarmonization](https://github.com/Jfortin1/ComBatHarmonization) by Jean-Philippe
  Fortin.

## What this repository adds

Compared with the original MATLAB function `combat.m`:

- the estimated parameters are returned, so they can be applied to new subjects;
- a reference batch can be chosen (M-ComBat).

Compared with the Python version of Inês Won Sampaio:

- only the functions are translated, not the scikit-learn class;
- the options `eb = False` and `mean_only = True` are not available;
- the apply function is for new subjects only. The harmonized data of the estimation sample are
  returned by the estimate function;
- features with null residual variance receive the median variance of the other features.

## Repository structure

```
neurocombat_matlab/
├── combat_model/
│   ├── neurocombat_estimate_inesw_with_ref.m   estimate parameters and harmonize the sample
│   ├── neurocombat_apply_inesw_with_ref.m      apply the parameters to new subjects
│   └── helper_functions/                       empirical Bayes functions by J.-P. Fortin
├── Example_Application.m                       complete example on simulated data
├── CITATION.cff
├── LICENSE
└── THIRD_PARTY_LICENSES.txt
```

## Installation

Download or clone the repository and add the functions to the MATLAB path:

```matlab
addpath(genpath('path/to/neurocombat_matlab/combat_model'));
```

The Statistics and Machine Learning Toolbox is required (`dummyvar`).

## Which mode to use

| Situation | Mode | What to do |
|---|---|---|
| Harmonize one multi-site sample | ComBat | estimate with `ref_batch = []` |
| Training and test sets from the same sites | ComBat | estimate on training, apply to test |
| One site must remain unchanged | M-ComBat | estimate with `ref_batch` = label of that site |
| New site, not included in training | M-ComBat | estimate on [harmonized training, new site], with the training set as reference |

## Usage

Data are **features x subjects**. `batch` contains numeric labels. `mod` contains the covariates to
preserve (subjects x covariates), without intercept and with categorical variables as dummies.

**ComBat: estimate on training, apply to test**

```matlab
[train_harm, ~, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels] = ...
    neurocombat_estimate_inesw_with_ref(dat_train, batch_train, mod_train, 1, []);

test_harm = neurocombat_apply_inesw_with_ref(dat_test, batch_test, gamma_star, delta_star, ...
    stand_mean, mod_mean, var_pooled, batch_levels);
```

**M-ComBat: batch 1 is the reference**

```matlab
[train_harm, ~, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels, ~, ...
    mod_mean_ref, ref_batch] = ...
    neurocombat_estimate_inesw_with_ref(dat_train, batch_train, mod_train, 1, 1);

test_harm = neurocombat_apply_inesw_with_ref(dat_test, batch_test, gamma_star, delta_star, ...
    stand_mean, mod_mean, var_pooled, batch_levels, mod_mean_ref, ref_batch);
```

**M-ComBat: new site moved to the scale of a harmonized training set**

```matlab
n_train = size(train_harm, 2);
n_new = size(dat_new, 2);
batch = [ones(n_train, 1); 2 * ones(n_new, 1)];          % 1 = training (reference), 2 = new site
harm = neurocombat_estimate_inesw_with_ref([train_harm, dat_new], batch, [mod_train; mod_new], 1, 1);
new_harm = harm(:, n_train + 1:end);
```

All inputs and outputs are described in the help of each function, for example
`help neurocombat_estimate_inesw_with_ref`. `Example_Application.m` shows the first two cases.

## Notes

- Harmonize each type of measure separately (for example cortical thickness, volumes, FA).
- The data cannot contain missing values or features that are constant across subjects.
- The apply function accepts only batches included in the estimation. For a new site use M-ComBat.
- The covariates of new subjects are not used by the apply function: data are standardized with the
  average covariate contribution of the training set, or of the reference batch with M-ComBat.
- `bayesdata_without_covariates` is on the standardized scale, not in the original units.

## Comparison with the other versions

On simulated data (40 features, 100 subjects and 21 new subjects, 3 batches), with and without
reference batch and with parametric and non-parametric adjustments:

- the results match the Python functions of Inês Won Sampaio, for both estimate and apply (maximum
  absolute difference below 1e-6);
- without reference batch, the estimate function matches `combat.m` by J.-P. Fortin (maximum absolute
  difference below 1e-5). As in the Python version, the convergence threshold of the parametric
  estimate is 0.0001, while `combat.m` uses 0.001.

The comparison was run in GNU Octave.

## References

- Original ComBat model: Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression
  data using empirical Bayes methods. *Biostatistics* 2007;8:118-127.
- ComBat for diffusion imaging: Fortin JP, et al. Harmonization of multi-site diffusion tensor imaging
  data. *NeuroImage* 2017;161:149-170.
- ComBat for cortical thickness: Fortin JP, et al. Harmonization of cortical thickness measurements
  across scanners and sites. *NeuroImage* 2018;167:104-120.
- Reference batch (M-ComBat): Stein CK, et al. Removing batch effects from purified plasma cell gene
  expression microarrays with modified ComBat. *BMC Bioinformatics* 2015;16:63.
- ComBat in machine learning frameworks: Sampaio IW, et al. Comparison of Multi-site Neuroimaging Data
  Harmonization Techniques for Machine Learning Applications. *IEEE EUROCON 2023*, 307-312.
  doi: 10.1109/EUROCON56442.2023.10198911

## How to cite

If you use this code, please cite this repository (see `CITATION.cff`), the work of Sampaio et al.
(2023) and the ComBat papers above that apply to your analysis.

## License

MIT License (see `LICENSE`). The licences of the original projects are in
`THIRD_PARTY_LICENSES.txt`.

## Contact

Emma Tassi - [email to be added]
