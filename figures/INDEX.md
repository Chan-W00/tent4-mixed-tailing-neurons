# Index of scripts by figure panel

One directory per panel of the published figures, named by its panel letter. The
directory holds every script that draws that panel and computes its statistics, and the
exact invocation that produced the artwork in the paper: a `RUN.txt` in 99 of the 112
directories, and a `run.sh` that runs the whole recipe in the other thirteen, the mEPSC
and behaviour panels of Figures 2 and S2.

A script that several panels share is present in each of their directories, so that a
panel directory can be run on its own.

## Figure 1. TENT4A/B deletion reduces dendritic complexity, spine density and excitatory synapses

| panel | scripts |
|---|---|
| `1b/` | `collect_vivo_sholl.R`, `row_align.R`, `sholl_anova.R`, `sholl_vivo.R` |
| `1c/` | `morphology_scatter.R` |
| `1d/` | `morphology_scatter.R` |
| `1f/` | `identify_source_nd2.py` |
| `1g/` | `collect_vitro_sholl.R`, `row_align.R`, `sholl_anova.R`, `sholl_vitro.R` |
| `1h/` | `morphology_scatter.R` |
| `1i/` | `morphology_scatter.R` |
| `1j/` | `identify_source_nd2.py` |
| `1k/` | `row_align.R`, `spine_scatter.R`, `spine_welch_holm.R` |
| `1l/` | `identify_crop_region.py` |
| `1m/` | `collect_synbot_puncta.R`, `puncta_scatter.R`, `row_align.R` |

## Figure 2. Disruption of TENT4A/B function impairs neuronal activity and alters behavior

| panel | scripts |
|---|---|
| `2b/` | `extract_cdf_from_pdf.py`, `mepsc_cumulative_inset.R`, `run.sh` |
| `2c/` | `extract_cdf_from_pdf.py`, `mepsc_cumulative_inset.R`, `run.sh` |
| `2e/` | `raster_pair.py`, `spk_reader.py`, `spk_to_raster_json.py` |
| `2f/` | `adj_pkgstyle_panels.py`, `adj_pkgstyle_panels_fit.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |
| `2g/` | `adj_pkgstyle_panels.py`, `adj_pkgstyle_panels_fit.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |
| `2h/` | `adj_pkgstyle_panels.py`, `adj_pkgstyle_panels_fit.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |
| `2j/` | `behav_scatter.R`, `run.sh` |
| `2k/` | `behav_scatter.R`, `run.sh` |
| `2m/` | `behav_scatter.R`, `run.sh` |
| `2o/` | `behav_scatter.R`, `run.sh` |
| `2q/` | `behav_scatter_cfc05.R`, `parse_behaviour_pptx.R`, `run.sh` |

## Figure 3. TENT4A/B selectively maintains dendritically targeted mRNAs in mouse brain and cultured neurons

| panel | scripts |
|---|---|
| `3a/` | `label_layout.R`, `recolour_svg_house.R`, `svg_recolour_to_png.R`, `volcano_40mm.R` |
| `3b/` | `label_layout.R`, `recolour_svg_house.R`, `svg_recolour_to_png.R`, `volcano_40mm.R` |
| `3c/` | `ctx_hip_scatter_40mm.R`, `label_layout.R`, `recolour_svg_house.R`, `svg_recolour_to_png.R` |
| `3d/` | `rrho2_40mm.R` |
| `3e/` | `gsea_ctx_hip.R`, `gsea_enrichment_35mm.R` |
| `3f/` | `build_prior_lists.py`, `previous_lists_dotplot_rebuilt_70x40mm.R` |
| `3h/` | `rtqpcr_compiled.R`, `rtqpcr_heatmap.R`, `save_padded.R` |
| `3j/` | `soma_neurite_tagln_ns.R` |
| `3k/` | `soma_neurite_package.R` |

## Figure 4. Reduced mixed poly(A) tailing leads to destabilization of dendritically targeted mRNAs

| panel | scripts |
|---|---|
| `4b/` | `archive_export_actd_table.R`, `half_life_change_cdf.R` |
| `4c/` | `archive_export_actd_table.R`, `rna_level.R` |
| `4d/` | `FigS4A_points_mean_sd.R`, `actd_decay.R`, `actd_panel_row.R` |
| `4f/` | `archive_check_universe_vM35.py`, `archive_drs_stats.py`, `build_mtdown_drs_only.py`, `criteria_grid.py`, `label_layout.R`, `nonA_scatter.R` |
| `4g/` | `archive_check_universe_vM35.py`, `archive_drs_stats.py`, `build_mtdown_drs_only.py`, `check_row_geometry.py`, `criteria_grid.py`, `xyz_boxplots.R` |
| `4h/` | `archive_check_universe_vM35.py`, `archive_drs_stats.py`, `build_mtdown_drs_only.py`, `check_row_geometry.py`, `criteria_grid.py`, `xyz_boxplots.R` |
| `4i/` | `archive_check_universe_vM35.py`, `archive_drs_stats.py`, `build_mtdown_drs_only.py`, `check_row_geometry.py`, `criteria_grid.py`, `xyz_boxplots.R` |
| `4j/` | `archive_check_universe_vM35.py`, `archive_drs_stats.py`, `build_mtdown_drs_only.py`, `check_row_geometry.py`, `criteria_grid.py`, `xyz_boxplots.R` |
| `4k/` | `archive_drs_stats.py`, `build_tail_background_vM35.py`, `export_gene_tail_vM35.py`, `gene_tail_profile.R`, `gene_tail_row.R`, `tail_grid_stats.py` |
| `4l/` | `archive_drs_stats.py`, `build_mixtail_vM35.py`, `gene_heatmap_compact.R`, `gene_heatmap_matrix.py`, `gene_heatmap_panel.R` |
| `4m/` | `go_dotplot.R`, `gprofiler_go.R`, `run_gprofiler_vM35.py` |
| `4n/` | `hn_qpcr_bars.R` |
| `4o/` | `hn_actd_decay.R`, `hn_actd_grid_mouse_style.R`, `refit_corrected.py` |

## Figure 5. ZCCHC14 interacts with TENT4A/B and is involved in target selectivity in neurons

| panel | scripts |
|---|---|
| `5a/` | `label_layout.R`, `rbp_scatter_flip.R` |
| `5f/` | `anchor_box.R`, `cofactor_kd_heatmap.R`, `rtqpcr_compiled.R` |
| `5g/` | `export_down_deg.R`, `go_dotplot.R`, `gprofiler_go.R` |
| `5i/` | `sholl_vitro.R`, `sholl_z14_div7.R` |
| `5l/` | `raster_pair.py`, `spk_reader.py`, `spk_to_raster_json.py` |
| `5m/` | `adj_pkgstyle_panels.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |
| `5n/` | `adj_pkgstyle_panels.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |
| `5o/` | `adj_pkgstyle_panels.py`, `drawing_lib/mea_bn.py`, `drawing_lib/mea_two_group.py`, `package_code/baseline_check.py`, `package_code/baseline_pattern_check.py`, `package_code/bn_robustness.py`, `package_code/bn_support_panels.py`, `package_code/extra_panels.py`, `package_code/lmm_ancova.py`, `package_code/lmm_core.py`, `package_code/mea_bn.py`, `package_code/mea_two_group.py`, `package_code/run_all.py` |

## Figure 6. Conserved CNGG(N) stem-loops in the 3′ UTRs of neuronal mRNAs contribute to TENT4-dependent regulation

| panel | scripts |
|---|---|
| `6a/` | `fig6_region_cdf.R`, `fit_width.py`, `region_control.py` |
| `6b/` | `fig6ce_cdf.R`, `fig6e_conservation.R`, `fit_width.py` |
| `6d/` | `mpra_motif_cdf.R`, `mpra_motif_gc_2026-10-28.py`, `mpra_motif_test_2026-10-28.py`, `mpra_panel_data.py` |
| `6e/` | `mpra_motif_conserved.py`, `mpra_motif_delta.R`, `mpra_panel_data.py` |
| `6f/` | `fig6e_stemloop_grid.R`, `stemloop_coords.py`, `stemloop_radiate.py` |
| `6g/` | `fig6_reporter.R` |
| `6h/` | `FigS4FH_stats.R`, `apa_vM35.py`, `apa_wt_usage_reconstructed.py`, `iso_interaction.py`, `isoform_hit_fig4style.R`, `pas_schematic.R` |
| `6i/` | `FigS4FH_stats.R`, `apa_vM35.py`, `apa_wt_usage_reconstructed.py`, `iso_interaction.py`, `isoform_hit_fig4style.R`, `pas_schematic.R` |
| `6j/` | `build_read_retention.py`, `fig6_loop_retention_curve_abc.R`, `fit_width.py`, `loop_retention_abc.py`, `loop_retention_glmm.R`, `server/02_motif_ortholog_call.py`, `server/09_liftover_check.py`, `server/10_pair_alignments.py`, `server/11_threshold_stress.py`, `server/12_decompose_call.py`, `server/15_loop_offsets_ABC.py` |

## Figure S1. Generation and initial characterization of nervous system-specific *Tent4a*/*Tent4b* double conditional knockout mice

| panel | scripts |
|---|---|
| `s1b/` | `qpcr_ko_validation.R` |
| `s1c/` | `qpcr_ko_validation.R` |
| `s1d/` | `sublethality_donut.R` |
| `s1f/` | `body_weight_4w.R` |
| `s1g/` | `locate_representative_crops.py` |
| `s1h/` | `Batch_DAPI_NeuN_Counting_AllTIFs_v2.ijm`, `neun_density.R`, `s1h_neun_glmm.R` |
| `s1i/` | `01_cache_mip.py`, `02_vignette.py`, `03_find_columns.py`, `04_edge_stability.py`, `12_representative_files.py`, `17_pick_crops_um.py`, `18_panel_images_um.py`, `20_match_cells.py`, `21_search_rotated.py`, `23_search_outside_band.py`, `24_export_ome.py`, `layerlib.py`, `verify_strips_q90.py` |
| `s1j/` | `01_cache_mip.py`, `02_vignette.py`, `03_find_columns.py`, `04_edge_stability.py`, `05_segment.py`, `06_measure.py`, `07_area.py`, `08_quantify.py`, `11_panels.R`, `12_representative_files.py`, `13_layers.py`, `14_layer_panels.R`, `15_depth_um.py`, `16_depth_panels.R`, `17_pick_crops_um.py`, `18_panel_images_um.py`, `19_match_landmarks.py`, `20_match_cells.py`, `21_search_rotated.py`, `22_search_distribution.py`, `23_search_outside_band.py`, `24_export_ome.py`, `25_depth_anova.R`, `layerlib.py`, `qc_calls.py`, `qc_prelim.py`, `qc_sheets.py`, `run_all.sh` |
| `s1k/` | `01_cache.py`, `03_cells.py`, `06_pick_representative.py`, `07_panel_images.py`, `08_hoechst_match.py`, `09_export_rep.py`, `gliolib.py`, `measure_lib.py`, `rigid.py`, `soma_lib.py`, `verify_strips_q90.py` |
| `s1l/` | `01_cache.py`, `02_detect.py`, `03_cells.py`, `04_quantify.py`, `05_glia_panels.R`, `06_pick_representative.py`, `07_panel_images.py`, `08_hoechst_match.py`, `09_export_rep.py`, `gliolib.py`, `measure_lib.py`, `rigid.py`, `soma_lib.py` |

## Figure S2. Sparse single-neuron labeling, multi-electrode array recordings and behavior after loss of TENT4A/B activity

| panel | scripts |
|---|---|
| `s2d/` | `build_ae_long.py`, `mea_inh.R` |
| `s2e/` | `extract_sync_rendered.py`, `mea_pair_panels.py` |
| `s2f/` | `check_representative.py`, `convert_xlsx.py`, `export_traces.py`, `pick_representative.py`, `pick_similar_path.py`, `run.sh`, `trace_panel.R` |
| `s2g/` | `behav_controls.R`, `parse_behaviour_pptx.R`, `run.sh` |
| `s2h/` | `behav_controls.R`, `parse_behaviour_pptx.R`, `run.sh` |
| `s2i/` | `behav_controls.R`, `parse_behaviour_pptx.R`, `run.sh` |
| `s2j/` | `behav_controls.R`, `parse_behaviour_pptx.R`, `run.sh` |
| `s2l/` | `behav_scatter.R`, `run.sh` |

## Figure S3. Functional roles of TENT4A/B-dependent transcripts and recapitulation of their downregulation in cultured neurons

| panel | scripts |
|---|---|
| `s3a/` | `go_dotplot_75x45mm.R`, `gprofiler_go.R` |
| `s3b/` | `go_dotplot_75x45mm.R`, `gprofiler_go.R` |
| `s3c/` | `brain_anchor_heatmap.R`, `save_padded.R` |
| `s3d/` | `brain_anchor_heatmap.R`, `save_padded.R` |
| `s3e/` | `disease_enrichment_tall.R`, `enrichr_disease.R`, `run_all.sh` |
| `s3f/` | `inh_rs_analysis_DESeq2_upstream.R`, `label_drag.py`, `label_layout.R`, `run_all.sh`, `volcano_inh_35mm.R` |
| `s3g/` | `rrho2_40mm.R` |
| `s3h/` | `rrho2_40mm.R` |
| `s3i/` | `gsea_inh.R`, `gsea_inh_enrichment.R`, `run_all.sh` |

## Figure S4. Half-life, abundance and non-adenosine residues of TENT4A/B-dependent transcripts

| panel | scripts |
|---|---|
| `s4a/` | `archive_export_actd_table.R`, `half_life_wt.R` |
| `s4b/` | `go_dotplot.R`, `gprofiler_go.R` |
| `s4c/` | `FigS4CD_stats.R`, `drs_rnaseq_panels.R`, `label_layout.R` |
| `s4d/` | `FigS4CD_stats.R`, `drs_rnaseq_cor.R`, `drs_rnaseq_panels.R`, `label_layout.R`, `shrunk_scatter.R` |
| `s4e/` | `archive_check_universe_vM35.py`, `build_mtdown_drs_only.py`, `criteria_grid.py`, `dcko_overlap_bar.R` |
| `s4f/` | `build_mixtail_vM35.py`, `exon_source_audit_2026-11-30/compare.py`, `exon_source_audit_2026-11-30/convention.py`, `exon_source_audit_2026-11-30/extract_ens116.py`, `exon_source_audit_2026-11-30/genome_route.py`, `nonA_profile_panel.R`, `nonA_profile_stats.py`, `nonA_profiles_mtdown.py` |
| `s4g/` | `fig6_human_hesc_cdf.R`, `fit_width.py`, `human_hesc_panel_stats.py` |

## Figure S5. Production of epitope-tagged TENT4A/B mice and validation of cofactor knockdown

| panel | scripts |
|---|---|
| `s5e/` | `kd_efficiency_bars.R` |
| `s5f/` | `kd_cdf_pair.R`, `kd_target_cdf.R` |
| `s5g/` | `rrho2_40mm.R` |
| `s5h/` | `rrho2_40mm.R` |
| `s5i/` | `rrho2_40mm.R` |
| `s5j/` | `rrho2_40mm.R` |
| `s5k/` | `export_down_deg.R`, `go_dotplot.R`, `gprofiler_go.R`, `run_gprofiler_z2.py` |
| `s5l/` | `export_down_deg.R`, `go_dotplot.R`, `gprofiler_go.R`, `run_gprofiler_z2.py` |
| `s5m/` | `build_ae_long.py`, `mea_inh.R` |
| `s5n/` | `extract_sync_rendered.py`, `mea_pair_panels.py` |

## Figure S6. Specificity, conservation and reporter activity of predicted CNGG(N) stem-loops

| panel | scripts |
|---|---|
| `s6a/` | `fig6_shuffle_cdf.R`, `fit_width.py`, `server/08b_shuffle_exprmatched.py` |
| `s6b/` | `fig6s_prior_lists_bars.R`, `fit_width.py`, `prior_lists_motif_adjusted.py` |
| `s6c/` | `fig6ce_cdf.R`, `fit_width.py` |
| `s6d/` | `fig6s_position_map_ref.R`, `server/16_position_map.py` |
| `s6e/` | `crop_height.py`, `fig6s_mpra_cpm_qc.R`, `fit_width.py` |
| `s6f/` | `crop_height.py`, `fig6s_ctrl_reporter.R`, `fit_width.py`, `pad_top.py` |
| `s6g/` | `build_read_retention.py`, `crop_height.py`, `fig6s_retention_window.R`, `fig6s_retention_window_bars.R`, `fit_width.py`, `loop_retention_abc.py`, `loop_retention_glmm.R`, `pad_bottom.py`, `server/02_motif_ortholog_call.py`, `server/09_liftover_check.py`, `server/10_pair_alignments.py`, `server/11_threshold_stress.py`, `server/12_decompose_call.py` |

447 scripts in total.

## Panels with no script

These panels carry no code and so have no directory above. Each is a micrograph, an
immunoblot, a schematic or icon drawn in PowerPoint, or a plot made directly in GraphPad
Prism from the values in the paper's source data. Nothing was left out of this repository
for them; no script was ever written.

All but two of them carry no quantification. The two that report numbers are **Figure 5B**, the
TENT4B interactome, and **Figure 5K**, the puncta counts after *Zcchc14* knockdown. Each is the
same analysis as a panel whose code is here, `figure_5/5a/` for 5B and `figure_1/1m/` for 5K.

| figure | panels |
|---|---|
| Figure 1 | A, E |
| Figure 2 | A, D, I, L, N, P |
| Figure 3 | G, I |
| Figure 4 | A, E |
| Figure 5 | B, C, D, E, H, J, K |
| Figure 6 | C |
| Figure S1 | A, E |
| Figure S2 | A, B, C, K |
| Figure S5 | A, B, C, D |
