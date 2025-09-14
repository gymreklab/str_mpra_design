# STR MPRA design

This repository contains information on design of the hSTR oligo pool used in Zhang, et al. "Systematic evaluation of the impact of promoter proximal short tandem repeats on expression". While scripts here generate human and mouse libraries, only the human library was studied in that manuscript.

Set of analysis scripts to create a set of mouse and human arrays for the MPRA project. All `.Rmd` scripts are RMarkdown notebooks with associated rendered `.html` reported using `knitr`. See description for each below.

1. `1_transcript_filtering.Rmd` 
	1. Pull mouse and human transcripts from EMBL
	1. Filter by transcript type - "protein coding"
		1. Needs `biotypes.tsv`
	1. Keep top transcript for each gene to eliminate redundance. Use transcript support level for this.
	1. Check final number of transcripts per chromosome after filtering
	1. Outputs are saved to R data files:
		1. `data/explore/mouse_human_tx_info.rds`
		1. `data/explore/mouse_human_tx_info_filt.rds`
1. `2_str_filtering.Rmd`
	1. Download mouse and human STR reference sets from Github
	1. Filter
		1. Only autosomes
		1. Remove mixed motifs containing "/"
		1. Remove extremely large STRs >2Kb
		1. Summary plots at various points during analysis
		1. Output is saved in R data file: `data/explore/ref_strs_filt.rds`
1. `3_closest_tss_str_pairs.Rmd`
	1. Purely exploratory analysis; not used in final design
	1. Question: how close to TSS are the closest STR and 2nd closest STR respectively
1. `4_str_genomic_context.Rmd`
	1. Exploratory analysis; we decided on the "maximum context approach"
	1. Consider options for how to select genomic context around STRs
	1. How much genomic context can we capture
1. `5_tss_str_window_titration.Rmd`
	1. Titrate the window around the TSS to sample the most genes possible, while still fitting into the constraints of how many probes we can place on each array
	1. Outputs are saved to R data files:
		1. `data/explore/gene_wind_titr_2d.rds`
		1. `data/explore/gene_wind_titr_2d_smry.rds`
		1. `data/explore/tss_str_pairs.rds` - this is important output needed for building array in following script
1. `6_make_probes.Rmd`
	1. Main scripts for designing the arrays
	1. Depends on:
		1. List of filtered TSS/STR pairs: `data/explore/tss_str_pairs.rds`
		1. List of filtered transcripts `data/explore/mouse_human_tx_info_filt.rds`
		1. Reference fasta files `mm10.fa` and `hg38.fa`
		1. `hg38.hipstr_reference.bed.gz`
		1. `mm10.hipstr_reference.bed.gz`
	1. Calls `scripts/make_arrays_max_context.R` to generate probes
	1. Various diagnostic plots
	1. Outputs
		1. `data/explore/array_probes.rds`
		1. `design/array_probes.tsv`
		1. `design/probe_alig.html`: this requires `aha` command line tool
		1. `design/tss_str_pairs.tsv`
1. `7_split_probe_components.R`
	1. Script added later to make a detailed `.tsv` with probe subsequences split out from the probe sequence
	1. Input is `data/explore/array_probes_v4.rds`
	1. Output is `v4_121321_30bp/array_probes_split.tsv` - uploaded to Gdrive
