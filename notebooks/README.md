# `weber-shrader/notebooks`

This directory contains several notebooks to conduct the main analysis for the paper.

## Sub-directories and files
* `images/`: Images generated are outputted to this directory.

Figure-generating files:
* `anomaly_detection.ipynb`: Anomaly detection in Figure S8.
* `barcode_edit_map.ipynb`: Map of edit locations on fish, for Supplemental Figure S3.
* `barcodes_per_fish.ipynb`: Swarm plots for Figures 1E and 2G.
* `barcodes_s1.ipynb`: Figure 1F.
* `caterpillar.ipynb`: Caterpillar plots for Figure 4C and S7F.
* `clone_counts.ipynb`: Counts and plots clone records across experimental processing settings.
* `clone_size_distribution.ipynb`: Compares experimental and simulated clone-size distributions over time, including sensitivity comparisons.
* `cosine_s1.ipynb`: Cosine similarity plot for Figure 1C, before removing barcodes that appear in multiple fish.
* `cosines.ipynb`: Cosine similarity plots for Figures 1H, 1I, and S5.
* `correlation.ipynb`: Correlation plots for Figure 4B and S7E.
* `drift_vs_samples.ipynb`: Plotting drift confidence vs num. samples for Figures 3E and S7D.
* `extinction_ordering.ipynb`: Compares the ordering and initial frequencies of observed clone extinctions in experimental data and simulations.
* `fish_lifespan_sampling_course.ipynb`: Fish sampling time plot for Figure 2A.
* `gestalt_params.ipynb`: Gestalt parameter sensitivity in Figure S10.
* `homoplasy_summary.ipynb`: Fits and summarizes models for repeated barcode outcomes and unrecovered lineages, and compares predicted and observed barcode counts.
* `inference_strategy.ipynb`: Plots examples of inferred clone drift rates and the data used for inference for Figure 3C.
* `model_bias.ipynb`: The bias of model estimated drift rates, for Supplemental Table S2.
* `muller.ipynb`: Muller plots in Figures 2B-F and S4.
* `nanodrop_counts.ipynb`: Plots Nanodrop measurements across collections for individual fish. Figure TBD.
* `pie_charts.ipynb`: Creating pie charts for Figures 1D and S1.
* `pseudosperm.ipynb`: Pseudosperm parameter fit in Figure S11A.
* `replicate_validation.ipynb`: Validating the robustness of technical replicates for Figure S2.
* `rp_median.ipynb`: Summarizes fitted drift rates by scenario and compares estimates from full, early, and late time windows.
* `sample_simulations.ipynb`: Sample simulations for Figure 3B.
* `shannon_diversity.ipynb`: Shannon diversity plots for Figures 2J and S6.
* `significant_drift.ipynb`: Counting clones with significant drift for Figures 3D and S7B.
* `singleton_proportion.ipynb`: Singleton proportion plot in Figure S9.
* `sperm_decay.ipynb`: Sperm decay parameter fit in Figure S11B.
* `survivorship.ipynbs`: Survivorship plots for Figure 4D and S7G.
* `time_to_extinction.ipynb`: Explores clone extinction times and probabilities in experimental data and simulations. Figure TBD.
* `unedited.ipynb`: Tabulates the percentage of reads with the fully unedited barcode by fish and compares that fraction with the number of distinct barcodes.
* `violin.ipynb`: Violin plots for Figures 4A and S7C.

Other files:
* `analysis.py`: Helper functions and data loading that is used by most other notebooks in this directory.
* `anomaly_detection.py`: Helper code for `anomaly_detection.ipynb`.
