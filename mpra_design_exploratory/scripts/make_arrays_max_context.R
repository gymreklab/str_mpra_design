#!/home/momaksimov/anaconda3/envs/r4.2/bin/Rscript

# about: inital version of script to make probes from tss_str_pairs
# TODO: need to make all parameters inputs and not have 2 references hard-coded

# clean variables
rm(list = ls())

# options
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

# libraries
library(tidyverse)
library(fs)

#' Function for generating multiple experimental allele from an str
#' of different lengths with some flanking genomic context on the left and right
#' 
#' @param motif motif string e.g. ATCG
#' @param nrep_ref integer number of repeats in the reference
#' @param copy_var vector copies +/- from reference to use as small and large alleles, ref is medi
#' @param left_flank left flanking genomic context
#' @param right_flank right flanking genomic context
#' 
#' @return a 1 row data.frame with small,medi,large columns representing allele sequences
make_allele_constructs = function(motif, nrep_ref, copy_var, left_flank, right_flank) {
    # round the number of repeats
    nrep_ref = round(nrep_ref)

    # construct a vector of allele lengths in repeat units
    al_len_ru = (copy_var + nrep_ref)

    # adjust the allele lengths if fall below zero
    al_len_ru[al_len_ru < 0] = 0

    # generate sequences
    constr_seqs = map(al_len_ru %>% set_names(names(copy_var)), function(.x) {
    # constr_seqs = map(al_len_ru %>% set_names(c('small', 'medi', 'large')), function(.x) {
	# contruct the variant length based on number of required repeat units
	var_seq = rep(motif, times = .x) %>% str_c(collapse = '')
	
	# contruct the sequence of the variant plus genomic context
	var_context_seq = str_c(left_flank, var_seq, right_flank)

	# output
	return(var_context_seq)
    }) 

    # output
    return(as_tibble(constr_seqs))
}

#' Simple probe sequence constructor based on predefined global variables and input variant
#' with context and filler sequences
#' 
#' @param var_context_seq sequence string of variant with genomic context
#' @param filler_seq sequence string of the filler
#' 
#' @return a probe sequence
make_probe = function(var_context_seq, filler_seq) {
    str_c(c(FIVE_PRIME_ADAPT, var_context_seq, GIBSON_ASISI, filler_seq, BSAI_RECOG, GIBSON_BSAI_CUT), collapse = '')
}

#' From scratch function for reading fasta files
#' Deprecated: instead using fasta file reader from Biostrings:: 
#' 
#' @param fasta_lines vector of strings directly from read_lines(fasta_file)
#' 
#' @return a named list with names being record ids and values being record sequences
# read_fasta = function(fasta_lines) {
#     recs = list()
#     for (l in fasta_lines) {
# 	if (str_detect(l, '>')) {
# 	    rec_id = l
# 	    recs[rec_id] = ''
# 	    next
# 	} else {
# 	    recs[rec_id] = str_c(recs[rec_id], l)
# 	}
#     }
#     return(recs)
# }

#' Function to get flank lengths from a total window
#' accounts for odd number of base-pairs
#' 
#' @param wind total number of basepairs (left_flank + right_flank)
#' 
#' @return flank_len a 2 column tibble with left and right flank lengths
flanks_from_window = function(wind) {
    flank_len = wind/2
    tibble(l_len = floor(flank_len), r_len = ceiling(flank_len))
}

#' Function for querying genomic context
#' STR itself is also queried within the sequence
#' 
#' @param locs a data.frame with id,chr,pos,end,wind columns
#'  id,chr,pos,end are the id of the variant and its genomic coordinates
#'  wind is the sum of left and right flank genomic context to get
#' @param ref_fasta a path to the reference fasta file
#'
#' @return a data.frame with id,seq,r_len,l_en columns
query_genomic_context = function(locs, ref_fasta) {
    # prepare the regions_file
    regions_file = locs %>%
	distinct(id, chr, pos, end, wind) %>%
	arrange(chr, pos, end) %>%
	mutate(flank_lens = map(wind, ~as_tibble(flanks_from_window(.x)))) %>%
	unnest(flank_lens) %>%
	# mutate(locus = sprintf('%s:%d-%d', chr, pos-l_len+1, end+r_len+1)) # add window here
	mutate(locus = sprintf('%s:%d-%d', chr, pos-l_len, end+r_len)) # previous thought need to add +1, but don't anymore

    # write a regions file to a temp file for samtools faidx to query genome ref
    tmp_files = list(in_file = tempfile(), out_file = tempfile())
    write_tsv(regions_file %>% select(locus), tmp_files$in_file, col_names = FALSE)
    
    # read the fasta output
    # cmd = sprintf('samtools faidx --region-file %s %s', tmp_files$in_file, reffas[[ref]])
    # gseqs = read_lines(pipe(cmd)) %>% read_fasta
    cmd = sprintf('samtools faidx --region-file %s %s > %s', tmp_files$in_file, ref_fasta, tmp_files$out)
    system(cmd, wait = TRUE)
    gseqs = Biostrings::readDNAStringSet(tmp_files$out)

    # clean up
    tmp_files %>% walk(file_delete)
    
    # convert to tibble
    # gseqs = tibble(locus = names(gseqs), seq = gseqs %>% as.character)
    # gseqs = gseqs %>% mutate(locus = str_replace(locus, '>', ''))
    seqs = c(); for (i in 1:length(gseqs)) seqs = c(seqs, as.character(gseqs[[i]]))
    gseqs = tibble(locus = names(gseqs), seq = seqs)
    
    # check for dups
    if (gseqs %>% pull(locus) %>% duplicated %>% any) stop('Dups seqs detected from samtools faidx output')

    # check if all sequences were found
    if (!setequal(regions_file %>% pull(locus), gseqs %>% pull(locus))) 
	stop('Seqs not found or extra seqs found!')

    # join the genomic sequence to the str definition
    gseqs = regions_file %>% left_join(gseqs, by = 'locus')

    # check that the right amount of genomic context has been pulled for all strs
    if (
	!gseqs %>%
	    mutate(seq_len = nchar(seq) - (end - pos + 1)) %>%
	    mutate(check = seq_len == wind) %>%
	    pull(check) %>% all
	) stop('Wrong amount of genome context was pulled')

    # output
    return(gseqs %>% select(id, seq, r_len, l_len))
}

#' Function for to split flank for the str and check for consistency
#' 
#' @param str_info a data.frame with id,seq,pos,end,motif,nrep_ref,r_len,l_len
#' 
#' @return a data.frame with id,left_flank,str_seq,right_flank
split_flank = function(str_info) {
    str_info = str_info %>%
	mutate(str_len_bp = end - pos + 1) %>%
	mutate(
	    left_flank  = pmap_chr(list(seq, str_len_bp, l_len, r_len), function(.a, .b, .c, .d) str_sub(.a, 1, .c)),
	    str_seq     = pmap_chr(list(seq, str_len_bp, l_len, r_len), function(.a, .b, .c, .d) str_sub(.a, .c + 1, .c + .b)),
	    right_flank = pmap_chr(list(seq, str_len_bp, l_len, r_len), function(.a, .b, .c, .d) str_sub(.a, .c + 1 + .b, .c + .d + .b))
	)

    # check that all lengths are correct
    if (
	!all(str_info %>% mutate(check = nchar(seq) == nchar(left_flank) + nchar(str_seq) + nchar(right_flank)) %>% pull(check))
	) stop('Some lengths dont add up to expected')

    # check that the expected str was found
    if (
	!all(str_info %>% 
	     mutate(check = nchar(str_seq) == round(nchar(motif)*nrep_ref)) %>% 
	     pull(check))
	) stop('STR sequence not matching expected')

    # print example
    eg = str_info %>% slice_sample(n = 1)
    print('Pulled genomic context checks out')
    print('An example ...')
    print(eg$seq)
    print(str_c(c(eg$left_flank, eg$str_seq, eg$right_flank), collapse = '-'))
    print(sprintf('Query sequence length: %d = %d + %d + %d', 
        	  nchar(eg$seq), 
        	  nchar(eg$left_flank), 
        	  nchar(eg$str_seq), 
        	  nchar(eg$right_flank)))

    # output
    return(str_info %>% select(id, left_flank, str_seq, right_flank))
}

# user out
print('Start')

# file configs
tss_str_pairs_file = '../data/explore/tss_str_pairs.rds'
reffa_dir = '/projects/ps-gymreklab/resources/dbase'
reffiles_dir = '../data/inputs'
reffas = list(
    hg38 = path(reffa_dir, 'human', 'hg38', 'hg38.fa'),
    mm10 = path(reffa_dir, 'mouse', 'mm10', 'mm10.fa')
)

# desired construct for each STR
# 5'adapter-(var + genomic context)-3'adapter   total size = 230 nt
# 3'adapter: (gibson_asis)+(filler_bsai_recog)+(gibson_bsai_cut)

# construct configs
FIVE_PRIME_ADAPT = 'ACTGGCCGCTTGACG'
GIBSON_ASISI = 'CACTGCGGCTCCTGCGATCGC'
GLOBAL_FILLER_SEQ = 'TAACCAGGCGTGTTAGCTGCTGTGCTGTCCTACGAGTAAACAGTAGAGTCCGTGGGCACGCGAGCACGGTGAGTCGACTCTGGCCTCATCACCATTTAGTTTGCGCAAGCGCTCTTTTTATAGGACCTGTCTTACATCCCTCATTAACGGAATCGATTACCGGCTAGCGTTGAAATGGAGAAACCGGCTTGCAGTCGAAA'
BSAI_RECOG = 'GGTCTC'
GIBSON_BSAI_CUT = 'TGTCGATCGCGTCGACGAAC'
PROBE_LEN = 230
COPY_VAR = c(m5 = -5, ref = 0, p3 = 3, p5 = 5) # relative to central allele

# calculate the total length of required elements and from this derive the maximum allowed size of (variant + context)
req_elem_len = list(FIVE_PRIME_ADAPT, GIBSON_ASISI, BSAI_RECOG, GIBSON_BSAI_CUT) %>%
    map(nchar) %>% unlist %>% sum
max_var_context_len = PROBE_LEN - req_elem_len

# read pre-computed TSS/STR pairs
tss_str_pairs = readRDS(tss_str_pairs_file)

# load reference str sequence to get motif len
ref_files = list(hg38 = 'hg38.hipstr_reference.bed.gz', 
		 mm10 = 'mm10.hipstr_reference.bed.gz')

# read reference STR sets
ref_strs = map_df(ref_files, 
		  ~read_tsv(path(reffiles_dir, .x), 
			    col_names = c('chr', 'pos', 'end', 'motif_len', 'nrep_ref', 'id', 'motif'),
			    col_types = cols(chr = 'c', nrep_ref = 'd', id = 'c', motif = 'c', .default = 'i')),
		  .id = 'organism')

# join motif information onto tss/str pairs
tss_str_pairs = tss_str_pairs %>%
    left_join(ref_strs %>% select(organism, id, motif, motif_len, nrep_ref), by = c('organism', 'str_id' = 'id')) %>%
    mutate(rep_len_bp = motif_len*nrep_ref)

# filter out pairs with ambiguous motifs
# TODO: this filtering should be in an upstream script
# tss_str_pairs = tss_str_pairs %>% filter(!str_detect(motif, '/'))

# query the str and genomic context
# request maximum amoung of context based on the large allele nrep_ref + COPY_VAR
# probe can't be synthesized if context < 0
str_genome_context = map_df(list(hg38 = 'hg38', mm10 = 'mm10'), function(ref) {
    # ref = 'mm10'
    print(ref)

    # run query
    tss_str_pairs %>%
	filter(organism == ref) %>%
	distinct(str_id, str_chr, str_pos, str_end, nrep_ref, motif) %>%
	mutate(large_al_len = (round(nrep_ref) + max(COPY_VAR))*nchar(motif)) %>%
	mutate(context_len = max_var_context_len - large_al_len) %>%
	filter(context_len >= 0) %>%
	select(id = str_id, chr = str_chr, pos = str_pos, end = str_end, wind = context_len) %>%
	# slice_sample(n = 100) %>%
	query_genomic_context(ref_fasta = reffas[[ref]])
}, .id = 'organism')

# split flanking sequences from the str
flank_seqs = map_df(list(hg38 = 'hg38', mm10 = 'mm10'), function(ref) {
    str_genome_context %>%
	filter(organism == ref) %>%
	left_join(tss_str_pairs %>% distinct(organism, str_id, str_pos, str_end, motif, nrep_ref), by = c('organism', 'id' = 'str_id')) %>%
	select(organism, id, seq, pos = str_pos, end = str_end, r_len, l_len, motif, nrep_ref) %>%
	split_flank
}, .id = 'organism')

# make constructs
constructs = tss_str_pairs %>%
    distinct(organism, id = str_id, motif, nrep_ref) %>%
    inner_join(flank_seqs, by = c('organism', 'id')) %>%
    mutate(constr_seqs = pmap(list(motif, nrep_ref, left_flank, right_flank), 
			      function(.a, .b, .c, .d) make_allele_constructs(motif = .a, nrep_ref = .b, copy_var = COPY_VAR, left_flank = .c, right_flank = .d))) %>%
    unnest(constr_seqs)

# finish constructs by appending required elements
constructs = constructs %>%
    # select(organism, id, motif, nrep_ref, small, medi, large) %>%
    select(organism, id, motif, nrep_ref, all_of(names(COPY_VAR))) %>%
    pivot_longer(cols = names(COPY_VAR), names_to = 'allele', values_to = 'var_context_seq') %>%
    mutate(filler_len = max_var_context_len - nchar(var_context_seq)) %>%
    mutate(filler_seq = str_sub(GLOBAL_FILLER_SEQ, 1, filler_len)) %>%
    mutate(probe_seq = map2_chr(var_context_seq, filler_seq, ~make_probe(.x, .y)))

# remove any which are too long (shouldn't be any)
constructs = constructs %>%
    mutate(probe_len = nchar(probe_seq)) %>%
    # skimr::skim(probe_len)
    filter(probe_len <= PROBE_LEN)

# check
# constructs %>% skimr::skim(probe_len)
# constructs %>% select(probe_seq)

# generate a nested tibble for diagnostic purposes
mpra_data = constructs %>%
    nest(probe_data = c(allele, var_context_seq, filler_len, filler_seq, probe_seq)) %>%
    left_join(str_genome_context, by = c('organism', 'id')) %>%
    left_join(flank_seqs, by = c('organism', 'id'))

# save constructs
out_dir = '../data/explore'; dir_create(out_dir)
out_file = path(out_dir, '/array_probes.rds')
mpra_data %>% saveRDS(out_file)

# user out
print('Done')
