# Vocal convergence and social behavior in budgerigars

[![Website](https://img.shields.io/badge/website-analysis%20report-408AB4)](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/)
[![Publish website](https://github.com/maRce10/vocal_convergence_and_social_behavior_budgies/actions/workflows/publish.yml/badge.svg)](https://github.com/maRce10/vocal_convergence_and_social_behavior_budgies/actions/workflows/publish.yml)

Statistical analysis of how social interactions (proximity, affiliative and agonistic interactions) and vocal convergence influence each other in budgerigars (*Melopsittacus undulatus*).

## Question

Budgerigars learn their contact calls throughout life, and birds that interact often tend to sound alike. This project asks in which direction the link goes: do social interactions make two birds' calls converge, or do birds that already sound alike interact more? It also asks which kind of interaction matters: being close together, affiliative interactions or agonistic interactions.

## Study design

- 12 groups of 4 birds (48 birds), 6 groups in each of two treatments (Young and Old), giving 72 dyads
- Calls recorded in 5 consecutive acoustic blocks (49,573 calls)
- Social behavior scored from video in 4 social blocks, each recorded during the next acoustic block, so the first acoustic block is a baseline before any social observation
- Proximity scored by scan sampling (birds < 10 cm apart, about 22 scans per dyad per block); affiliative and agonistic interactions recorded as actor-recipient edge lists

## Analysis in brief

1. **Acoustic measurement.** Each call is described by its BirdNET V2.4 embedding (1,024 values from a 2 s clip of the call with its real background, padded with background noise and band-limited to 0.5–8 kHz). MFCC summaries and spectral measures were measured in the same band for comparison.
2. **Dimension reduction.** Each feature set is reduced by PCA, keeping only the components that carry more variance than shuffled data (parallel analysis).
3. **Choice of representation.** BirdNET groups calls more clearly than MFCC and spectral measures (silhouette width and modularity against shuffled data), so it was used for the analysis.
4. **Acoustic distance.** For each dyad and block, the energy distance between the two birds' sets of calls, with a bootstrap standard error (100 resamples). Birds with fewer than 10 calls in a block are excluded.
5. **Models** (Bayesian, `brms`), with group and multi-membership dyad random effects:
   - Model 1: acoustic distance at *t* on the previous distance and on social behavior during the same period (change in acoustic distance)
   - Model 2: joint cross-lagged model of acoustic distance and the three social responses, each on the previous block's values
   - Co-occurrence model of convergence and affiliation after agonism
   - Robustness checks: placebo with future social behavior, and prior sensitivity

## Main results

- Agonistic interactions predict convergence in the next block
- Affiliative interactions go with convergence in the same period
- Agonism is also followed by more affiliative interactions in the next block; dyads that converged more tended to be more affiliative (suggestive only)
- Proximity has no detectable effect, and acoustic distance does not clearly predict later social behavior
- The placebo model with future social behavior finds no effects, so a stable dyad trait is an unlikely explanation

Effect sizes and credible intervals are on the website.

## Website

The rendered analysis report, with code, results and figures, is at **[marce10.github.io/vocal_convergence_and_social_behavior_budgies](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/)**:

- [Home](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/): overview, choice of acoustic representation and main results
- [Feature measurement](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/scripts/feature_measurement.html): how calls are measured (MFCC, spectral, BirdNET), reduced and compared with energy distance
- [Statistical analysis](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/scripts/stats_v06_birdnet.html): data preparation, Models 1 and 2, co-occurrence model and robustness checks
- [Acoustic space](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/scripts/acoustic_space_report.html): parallel analysis, UMAP projections and cluster scores for the three representations
- [Repertoire distances](https://marce10.github.io/vocal_convergence_and_social_behavior_budgies/scripts/repertoire_distances_report.html): pairwise energy distances between birds, their precision and agreement between BirdNET and MFCC

## Repository structure

```
_quarto.yml, index.qmd, styles.css      Quarto website configuration (cached code results in _freeze/)
_figure-download.html                   Adds a download button below each figure
.github/workflows/publish.yml           GitHub Actions workflow that builds the website and deploys it to GitHub Pages
scripts/
  feature_measurement.qmd               How calls are measured and how distances are computed
  stats_v06_birdnet.qmd                 Statistical analysis (BirdNET acoustic distances)
  acoustic_space_report.qmd             Acoustic space: PCA by parallel analysis, UMAP and grouping scores
  repertoire_distances_report.qmd       Pairwise energy distances between birds' repertoires
  chain_model_birdnet.R                 Co-occurrence model of convergence and affiliation
  birdnet_pipeline/                     Python code for BirdNET embeddings, principal components and energy distances
  qmd.css                               Style sheet for the rendered reports
output/figures/                         Figures shown on the website
```

## Reproducibility

The website is built from the cached results in `_freeze/`, so GitHub Actions does not need R or the data. To update it, render the website locally (`quarto render`) and commit `_freeze/` together with the edited `.qmd` files.

Slow steps (MFCC and spectral measurement, BirdNET embeddings, bootstrap distances, model fits) are run once and their outputs saved in `data/processed/`; the reports read these files instead of recomputing them. Fitted `brms` models are cached in `data/processed/fits/`.

Software: R with `brms` (cmdstanr backend), `warbleR`, `ggplot2` and `viridisLite`; Python with BirdNET V2.4 (TFLite), NumPy and SciPy for the BirdNET pipeline.
