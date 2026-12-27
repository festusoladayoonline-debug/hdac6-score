
# HDAC6-Score — Run Summary

## Primary Contribution: Paired-Isoform Selectivity Model
This run's headline result is the HDAC6-vs-HDAC1 **Selectivity Index model**
(paired subset n=3725), not the activity classifier -- see Section 0
for why, and the comparator papers cited there (Liu et al., *J Pharm Anal*, 2025;
Dogan, *J Comput Biophys Chem*, 2024) — this notebook's differentiator is the validation
apparatus wrapped around the selectivity model, not the mere existence of one (Dogan
already established selectivity-window ML modeling as feasible for this isoform pair).
- Best selectivity classifier: **RandomForest** -- PR-AUC: 0.842
- Best selectivity regressor: **XGBoost_tuned** -- RMSE: 0.764
- Y-randomization: PASS -- signal distinguishable from chance
- **Status:** paired subset is 59% of the activity set (n=3725) -- not a small-n regime this run, so nested CV (0.854 +/- 0.038) and multi-seed stability (0.866 +/- 0.044) back this model with the same statistical footing as the activity model (Section 9b.3) -- report with equal confidence, not as a lower-tier result

## Dataset
- HDAC6 curated compounds: 6343 (raw pull: 9749)
- HDAC1 curated compounds: 8028 (raw pull: 11792)
- Paired (both targets) subset: 3725
- High-variance duplicate compounds flagged: 48
- Unique Murcko scaffolds: 2798 / 6343 compounds (44.1%)
- Final descriptor count (post correlation pruning, |r|>0.95): **32**
  (of 45 computed; 13 dropped -- see VIF check
  in Section 4 for the secondary multicollinearity screen)
- Feature space: 41 descriptors (physicochemical/3D/drug-likeness) + 20
  Morgan-fingerprint PCA components (activity model), 10 components (selectivity model)

## Activity Model (supporting infrastructure for the selectivity model above)
- Best classifier: **SVM_tuned** -- PR-AUC: 0.979, ROC-AUC: 0.904
- Best regressor: **SVR_tuned** -- RMSE: 0.686, R2: 0.596
- Calibration (Brier score): 0.0842
- Chemotype-stratified breakdown: see table in Section 9 (dominant vs. minority family)
- All 5 classifier architectures, including k-NN, are trained imbalance-aware
  (class_weight/scale_pos_weight natively, or via an imblearn RandomOverSampler
  pipeline for k-NN -- see Section 7)

## Applicability Domain (Jaccard/Tanimoto metric)
- Test-set AD coverage: 98.4%
- Drug-repurposing library: 122/1211 excluded by the
  15-heavy-atom size filter; of the 1089 remaining,
  23.7% (258/1089) pass the AD check

## Drug Repurposing (ligand-based only)
- Scored with both the activity and selectivity models; top candidate and full ranked
  list: see hdac6_drug_repurposing_shortlist.csv. This is a ligand-based
  prioritization output intended for future experimental follow-up -- no
  structure-based/docking step is included in this pipeline.
- Pre-filtered (Section 10b.1) to exclude exact/near-duplicate (Tanimoto>=0.95)
  matches against the HDAC6/HDAC1 training data: 42/1253
  candidates excluded on that basis before AD/size filtering and scoring.

## Deployment
- All model/scaler/PCA/metadata assets exported to app_assets/ -- ready for the
  Streamlit app (ligand-based prediction only).

## Known Limitations (stated explicitly, not buried)
- **Selectivity model (primary novelty): paired subset is 59%
  the size of the activity set (n=3725 vs 6323) -- NOT a small-n regime this run, so the same nested CV / multi-seed stability rigor as the activity model was applied (Section 9b.3), not skipped.
  Point estimates alone should not be reported without the accompanying bootstrap 95% CI and
  Y-randomization result (Section 9b) regardless.**
- k-NN classifiers (activity and selectivity) are wrapped in an imbalance-aware
  resampling pipeline (RandomOverSampler) since they have no native class-weighting;
  interpret their metrics as comparable in spirit to, but not identical in
  mechanism to, the other four class-weighted architectures.
- Regressor R2 values are modest (heterogeneous pooled ChEMBL data, scaffold-disjoint
  split); Spearman rank correlation (see Section 9) is the more relevant metric if
  the use case is prioritization/ranking rather than exact potency prediction.
- No structure-based (docking/MD) confirmation step is included by design -- this is
  a ligand-based scoring pipeline; the selectivity model is the mechanism used here
  for reasoning about isoform specificity instead.
