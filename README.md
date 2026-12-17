[![Abcdspec-compliant](https://img.shields.io/badge/ABCD_Spec-v1.1-green.svg)](https://github.com/brain-life/abcd-spec)

# Task fMRI QC, Etzel 2023

Checks a task fMRI run after fMRIPrep, following the FMRI Open QC protocol of Etzel (2023): motion censoring
from fMRIPrep's confounds, trial-by-trial behaviour from the events file, and the temporal mean, standard
deviation and tSNR images. Criteria A–C rate the run **include** or **exclude**; criterion D (the images) is
for a person to judge.

The protocol comes from:

> Etzel JA (2023). Efficient evaluation of the Open QC task fMRI dataset. *Front. Neuroimaging* 2:1070274.
> https://doi.org/10.3389/fnimg.2023.1070274

Her code is at https://osf.io/ht543/ (`openQC_fMRIQC.rnw`, `openQC_behav.rnw`; R and knitr, Apache-2.0);
it is ported here to Python, with the same plots. Part of the brainlife.io Apps built from the Frontiers
Research Topic *Demonstrating Quality Control (QC) Procedures in fMRI*
(https://www.frontiersin.org/research-topics/33922).

## Inputs

| Input | Datatype | Use |
|---|---|---|
| `confounds` | `neuro/regressors` (from the fMRIPrep App) | `framewise_displacement`, `trans_*`, `rot_*` |
| `task` | `neuro/func/task` (raw run) | its `events.tsv` (onset, duration, trial_type; response, reaction_time and accuracy when present) and `RepetitionTime` |
| `bold` (optional) | `neuro/func/task` (preprocessed, from fMRIPrep) | mean, sd and tSNR images |

## Outputs

| Output | Datatype | Contents |
|---|---|---|
| `report` | `report/html` | `html/index.html` with the measures, movement and behaviour plots and the images; `qc_verdict.json` |
| `regressors` | `neuro/regressors` | the fMRIPrep confounds with a `censor` column (1 kept, 0 censored at FD > 0.9 mm) |

Both outputs carry the tag `qc-include` or `qc-exclude`, with the measures in `meta.qc`.

## Criteria (paper Methods)

- **A.** Frames with FD > 0.9 mm are censored; a run with 20% or more of its frames censored is omitted.
- **B.** A participant with usable data for fewer than half of the trials is excluded. Here a trial is usable
  when no frame between its onset and onset + duration is censored.
- **C.** No response to 5 or more trials in a row, or to more than 40% of trials, excludes (from the HCP).
  Expected trial counts can be checked with `expected_trials`, for example `CONTROL:24,TASK:40` for the
  Open QC `pamenc` task.
- **D.** The temporal mean should resemble the template anatomy; in the standard deviation, vessels and the
  brain edge should be brightest; tSNR should be high and even in grey matter. Judged by eye.

## Example results

Test runs on brainlife.io (quartz @ IU, December 2026) on three subjects of [ds000030](https://openneuro.org/datasets/ds000030) (UCLA Consortium for Neuropsychiatric Phenomics, the source of the Open QC task data), the paired-associates encoding task (`pamenc`).
The inputs came from the fMRIPrep App on brainlife.io.

| Subject | Rating | Censored (FD > 0.9 mm) | Usable trials | Missed responses | Median tSNR in brain |
|---|---|---|---|---|---|
| 10506 | include | 0 of 242 | 64 of 64 | 0 | 57.8 |
| 10517 | include | 0 of 242 | 64 of 64 | 1 | 82.0 |
| 10523 | include | 0 of 242 | 64 of 64 | 1 | 65.9 |

Trial counts matched the expected `CONTROL:24,TASK:40` in all three. The mean, sd and tSNR images (criterion D)
are in the report, to judge by eye. Each data object carries a `qc-<rating>` tag, and every metric is in `meta.qc`.

## Running locally

```
echo '{"regressors": "regressors.tsv", "events": "events.tsv", "bold": "bold.nii.gz", "tr": 2}' > config.json
./main      # needs singularity (brainlife/fsl:6.0.7.22 for Python with numpy, nibabel, matplotlib)
```

## Resources

1 core, 8 GB, a few minutes.
