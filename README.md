# GUCY1B1⁺ pericytes in human brain metastases — analysis code

```
pipeline/
  01_download_public_data.sh      GEO download (serial, resumable)
  02_make_sample_manifest.R       patient-mapped sample manifest
  03_per_sample_qc.R              per-sample QC, doublet removal, vascular-stromal gate
  03_input_adapters.R             per-dataset input adapters (sourced by 03)
  04_joint_atlas.R                modality-split joint atlases, mural/pericyte annotation
  05_readouts_and_statistics.R    patient-level readouts, depth matching, T1-T4 comparisons
  06_spatial_domains.R            spatial domain scoring and per-domain detection
figures/
  render_main_figures.py          figures for the report
  render_fig1_atlas.R
  render_fig7_example_violin.R
  render_spatial_fig.R
  build_html_report.py            self-contained HTML report assembly
```
