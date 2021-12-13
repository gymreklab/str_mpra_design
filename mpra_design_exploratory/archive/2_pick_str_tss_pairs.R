#!/home/momaksimov/anaconda3/envs/r4/bin/Rscript

# about:

# options
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

# wrappers around bedtools
prep_tss_bed = function(data, chrom = NULL) {
    data = data %>% mutate(chr = str_c('chr', chr))
    if (!is.null(chrom)) data = data %>% filter(chr == chrom)
    data %>%
	mutate(pos = tss, end = tss+1) %>% 
	arrange(chr, pos, end) %>%
	mutate(row_id = 1:n()) %>%
	mutate(strand = recode(strand, '1' = '+', '-1' = '-')) %>%
	select(chr, pos, end, gene_id, row_id, strand)
}
prep_str_bed = function(data, chrom = NULL) {
    if (!is.null(chrom)) data = data %>% filter(chr == chrom)
    data %>%
	arrange(chr, pos, end) %>%
	mutate(row_id = 1:n()) %>%
	mutate(strand = '+') %>%
	select(chr, pos, end, id, row_id, strand)
}
run_bedtools = function(tsss, strs, bedtools_cmd, chrom = NULL, w_dist = TRUE) {
    # set up temporary directory
    tmp_dir = 'tmp'; dir_create(tmp_dir)
    bed_files = list(
	tss = tsss %>% prep_tss_bed(chrom),
	str = strs %>% prep_str_bed(chrom),
	tss_file = tempfile(tmpdir = tmp_dir),
	str_file = tempfile(tmpdir = tmp_dir)
    )

    # write the bed files to temp location
    write_tsv(bed_files$tss, bed_files$tss_file, col_names = FALSE)
    write_tsv(bed_files$str, bed_files$str_file, col_names = FALSE)

    # first run bedtools intersect to find how frequently and STR overlaps a TSS
    col.names = c(str_c('tss_', c('chr', 'pos', 'end')), 
		  str_c('gene_', c('id', 'rid', 'strand')),
		  str_c('str_', c('chr', 'pos', 'end', 'id', 'rid', 'strand')))
    if (w_dist) col.names = c(col.names, 'dist')
    cmd = sprintf(bedtools_cmd, bed_files$tss_file, bed_files$str_file)
    ret = read_tsv(pipe(cmd), 
	     col_names = col.names, 
	     col_types = cols(.default = 'c'))
    # clean temp files
    file_delete(c(bed_files$tss_file, bed_files$str_file))

    # format columns
    ret = ret %>% mutate(across(c(matches('_(pos|end)$'), matches('_rid$')), as.integer))
    if (w_dist) ret = ret %>% mutate(dist = as.integer(dist))

    return(ret)
}

# summary funciton for TSS and STR pairs
tss_gene_smry = function(tx_info, tss_str_pairs) {
    # number of strs for a given window
    str_counts = tss_str_pairs %>% pull(str_id) %>% unique %>% length

    # gene coverage for a given window
    # some genes may not have an STR within a certain window
    gene_cov = tx_info %>% 
	select(gene_id) %>%
	left_join(tss_str_pairs %>% 
		    distinct(gene_id) %>%
		    mutate(in_set = TRUE), by = c('gene_id')) %>%
	mutate(in_set = replace_na(in_set, FALSE)) %>%
	count(in_set) %>%
	mutate(prop = n/sum(n)) %>%
	ungroup %>%
	filter(in_set) %>%
	pull(prop)

    # number of genes per str -> proportion of strs that are within a given window of multiple genes
    genes_per_str = tss_str_pairs %>%
	group_by(str_id) %>%
	summarise(n_genes_per_str = gene_id %>% unique %>% length, .groups = 'drop')
    str_redund = genes_per_str %>%
	count(n_genes_per_str, name = 'n_strs') %>%
	mutate(prop = n_strs/sum(n_strs)) %>%
	filter(n_genes_per_str > 1) %>%
	summarise(str_redund = sum(prop), .groups = 'drop') %>%
	pull(str_redund)

    # number of strs per gene
    strs_per_gene = tss_str_pairs %>%
	group_by(gene_id) %>%
	summarise(n_strs_per_gene = str_id %>% unique %>% length, .groups = 'drop')
    avg_strs_per_gene = strs_per_gene %>%
	summarise(avg_strs_per_gene = mean(n_strs_per_gene), .groups = 'drop') %>%
	pull(avg_strs_per_gene)

    # combine summary
    tibble(n_str = str_counts, gene_cov = gene_cov, str_redund = str_redund, avg_strs_per_gene = avg_strs_per_gene)
}

# libraries
library(tidyverse)
library(cowplot)
library(fs)

# download STRs reference sets
rawgit_url = 'https://raw.githubusercontent.com'
ref_files = list(hg38 = list(dir = 'HipSTR-Tool/HipSTR-references/master/human', 
			     file = 'hg38.hipstr_reference.bed.gz'), 
		 mm10 = list(dir = 'HipSTR-Tool/HipSTR-references/master/mouse', 
			     file = 'mm10.hipstr_reference.bed.gz'))
out_dir = '../data'; dir_create(out_dir)
walk(ref_files, function(.x) {
    out_file = path(out_dir, .x$file)
    # cmd = sprintf('wget %s -O %s', str_c(rawgit_url, '/', .x$dir, '/', .x$file), out_file)
    if (!file_exists(out_file)) download.file(str_c(rawgit_url, '/', .x$dir, '/', .x$file), dest = out_file, method = 'wget')
})

# read reference STR sets
ref_strs = map_df(ref_files, ~read_tsv(path(out_dir, .x$file), 
				    col_names = c('chr', 'pos', 'end', 'motif_len', 'nrep_ref', 'id', 'motif'),
				    col_types = cols(chr = 'c', nrep_ref = 'd', id = 'c', motif = 'c', .default = 'i')), 
		  .id = 'organism')

# query TSS for human and mouse transcripts
out_file = path(out_dir, 'mouse_human_tx_info.rds'); redo = FALSE
if (!file_exists(out_file) | redo) {
    # connect to Ensembl
    biomarts = list(
	mm10 = biomaRt::useEnsembl(
	    biomart = 'genes',
	    host = 'http://nov2020.archive.ensembl.org', 
	    dataset = 'mmusculus_gene_ensembl',
	    version = 102, verbose = TRUE),
	hg38 = biomaRt::useEnsembl(
	    biomart = 'genes',
	    host = 'http://http://uswest.ensembl.org', 
	    dataset = 'hsapiens_gene_ensembl',
	    version = 104, verbose = TRUE)
    )

    # get transcripts and associated TSS for all human ang mouse genes
    # no filter at this point
    attr_to_get = list(
	hg38 = c(
	    gene_id       = "ensembl_gene_id",
	    tx_id         = "ensembl_transcript_id",
	    gene_name     = "external_gene_name",
	    tss           = "transcription_start_site",
	    strand        = "strand",
	    chr           = "chromosome_name",
	    tss           = "transcription_start_site",
	    tx_type       = "transcript_biotype",
	    tx_pos        = "transcript_start",
	    tx_end        = "transcript_end",
	    # gencode_annot = "transcript_gencode_basic",
	    # embl_canon    = "transcript_is_canonical",
	    tx_tsl        = "transcript_tsl"
	    ),
	mm10 = c(
	    gene_id       = "ensembl_gene_id",
	    tx_id         = "ensembl_transcript_id",
	    gene_name     = "external_gene_name",
	    tss           = "transcription_start_site",
	    strand        = "strand",
	    chr           = "chromosome_name",
	    tss           = "transcription_start_site",
	    tx_type       = "transcript_biotype",
	    tx_pos        = "transcript_start",
	    tx_end        = "transcript_end",
	    # gencode_annot = "transcript_gencode_basic"

	    tx_tsl        = "transcript_tsl"
	)
    )
    tx_info = map(names(biomarts) %>% set_names(.), function(.x) {
	print(.x)
	biomaRt::getBM(
	    attributes = attr_to_get[[.x]],
	    # filters = c('transcript_biotype'), 
	    # values = list(c(c('protein_coding')), 
	    mart = biomarts[[.x]]) %>% as_tibble
    })
    
    # rename columns
    tx_info = map(names(biomarts) %>% set_names(.), function(.x) {
	tx_info[[.x]] %>% rename(all_of(attr_to_get[[.x]]))
    })

    # combine
    tx_info = tx_info %>% map_df(~.x, .id = 'organism')

    # text process TSL (transcript support levels)
    tx_tsl_recode = tx_info %>% 
	select(tx_string = tx_tsl) %>%
	distinct(tx_string) %>%
	mutate(tx_tsl = str_replace(tx_string, '^(.*)(\\(.*\\))$', '\\1') %>% str_trim) %>%
	mutate(tx_tsl = str_replace(tx_tsl, 'tsl', '') %>% recode("NA" = NA_character_)) %>%
	mutate(tx_tsl = if_else(tx_tsl == "", NA_character_, tx_tsl)) %>%
	mutate(tx_tsl = replace_na(tx_tsl, 999))
    tx_info = tx_info %>% 
	rename(tx_string = tx_tsl) %>%
	left_join(tx_tsl_recode, by = 'tx_string') %>%
	select(!tx_string)

    # calculate tx legnth
    tx_info = tx_info %>% mutate(tx_len = tx_end - tx_pos + 1)

    # check length
    # tx_info %>% skimr::skim(tx_len)

    # save data
    saveRDS(tx_info, out_file)
} else { tx_info = readRDS(out_file) }

# restrict to autosomes
tx_info  = tx_info %>% filter(chr %in% 1:23)
ref_strs = ref_strs %>% filter(chr %in% str_c('chr', 1:23))

# check any genes with dup names on different chromosomes
genes_per_chrom = tx_info %>% 
    map_df(~.x, .id = 'organism') %>%
    distinct(organism, chr, gene_name) %>%
    count(organism, gene_name, name = 'n_chr')

# filter out abundant RNAs
tx_info = tx_info %>% anti_join(genes_per_chrom %>% filter(n_chr > 1), by = 'gene_name')

# keep only protein coding transcripts
tx_info = tx_info %>% filter(tx_type == 'protein_coding')

# may still have multiple protein coding transcripts per gene
# filter transcripts by TSL (transcript support level) and length
# arrange first by TSL, then by len and keep the top transcript for each gene
tx_info = tx_info %>% 
    arrange(tx_tsl, desc(tx_len)) %>%
    distinct(organism, gene_id, gene_name, .keep_all = TRUE)

# pick all STRs within a certain window of each TSS
# tune window to get desired number of oligos per array
# window is total bp centered around TSS
# some genes may not have an STR within a given wind near its TSS: gene coverage will reflect this
# can get to higher gene coverage, but this means synthesizing a lot more STRs
# "STR redundancy": proportion of STRs in set which are within window of multiple genes
cache_file = path(out_dir, 'gene_wind_titr.rds'); redo = FALSE
winds = c(250, 500, 750, 1000, 1250, 1500, 1750, 2000) %>% set_names(.)
if (!file_exists(cache_file) | redo) {
    # find all STRs within a certain window of each TSS (allow TSS and STR to overlap to keep workflow simple)
    # note: window added to both sides
    # wind = 250
    gene_wind_titr = map_df(winds, function(wind) {
	print(wind)
	map_df(c('mm10', 'hg38') %>% set_names(.), function(.x) {
	    run_bedtools((tx_info  %>% split(.$organism))[[.x]], 
			 (ref_strs %>% split(.$organism))[[.x]], 
			 str_c("bedtools window -w ", wind, " -a %s -b %s"), w_dist = FALSE)
	}, .id = 'organism')
    }, .id = 'wind')
    saveRDS(gene_wind_titr, cache_file)
} else { gene_wind_titr = readRDS(cache_file) }

# window is actually 2X "wind" setting
gene_wind_titr = gene_wind_titr %>% mutate(wind = as.integer(wind)*2)

# calculate summary statistics on titration arrays
str_gene_smry = gene_wind_titr %>%
    select(organism, wind, gene_id, str_id) %>%
    nest(tss_str_pairs = !c(organism, wind)) %>%
    group_by(organism, wind) %>%
    summarise(smry = map(tss_str_pairs, ~tss_gene_smry(tx_info, .x)), .groups = 'drop') %>%
    unnest(smry)

# check on summary stats
str_gene_smry %>%
    pivot_wider(id_cols = wind, names_from = organism, 
		values_from = c(n_str, gene_cov, str_redund, avg_strs_per_gene)) %>%
    select(wind, contains('mm10'), contains('hg38')) %>%
    mutate(across(c(contains('gene_cov'), contains('str_redund')), ~sprintf('%0.1f%%', .x*100))) %>%
    mutate(across(contains('avg_strs_per_gene'), ~sprintf('%0.2f', .x)))
#  wind n_str_mm10 gene_cov_mm10 str_redund_mm10 avg_strs_per_gene… n_str_hg38 gene_cov_hg38
#   500       6326 13.6%         2.6%            1.23                     5754 11.9%        
#  1000      12772 23.9%         3.2%            1.41                    10007 18.7%        
#  1500      20194 32.8%         3.8%            1.64                    14816 24.9%        
#  2000      27949 38.8%         4.3%            1.92                    19931 30.3%        
#  2500      35883 43.1%         4.7%            2.23                    25432 34.4%        
#  3000      43835 46.0%         5.2%            2.56                    31195 37.7%        
#  3500      51752 48.2%         5.6%            2.90                    37036 40.1%        
#  4000      59616 49.5%         5.9%            3.26                    42864 41.8%        

# we want to pick values for wind for human and mouse which would give 100K probes -> 100/3K STRs b/c we'll have 3 variants per STR synthesized
# interpolate the right window for each organism and pick optimized window size
n_str = floor(100e3/3)
optim_wind = str_gene_smry %>%
    select(organism, wind, n_str) %>%
    nest(data = !organism) %>%
    group_by(organism) %>%
    summarise(fn = map(data, ~approxfun(x = .x$n_str, y = .x$wind, rule = 1)), .groups = 'drop') %>%
    mutate(optim_wind = map_dbl(fn, ~.x(n_str)))

# adjust windows down slightly and round to an even number to not overshoot the number of STR that can be fit on an array
optim_wind = optim_wind %>%
    mutate(optim_wind_adj = signif(optim_wind*0.95, 2))
# organism fn     optim_wind optim_wind_adj
# hg38     <fn>        3183.           3000
# mm10     <fn>        2339.           2200

# find set of optimized TSS/STR pairs
optim_tss_str_pairs = optim_wind %>%
    select(organism, optim_wind_adj) %>%
    mutate(tss_str_pairs = map2(organism, optim_wind_adj, function(.x, .y) {
	run_bedtools(tx_info  %>% split(.$organism) %>% .[[.x]],
		     ref_strs %>% split(.$organism) %>% .[[.x]],
		     str_c("bedtools window -w ", .y/2, " -a %s -b %s"), w_dist = FALSE)
    }))

# save list of STR/TSS pairs
out_file = path(out_dir, '/tss_str_pairs.rds')
optim_tss_str_pairs %>% 
    select(!optim_wind_adj) %>%
    unnest(tss_str_pairs) %>%
    saveRDS(out_file)
