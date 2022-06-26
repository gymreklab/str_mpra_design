#!/home/momaksimov/anaconda3/envs/r4/bin/Rscript

# about: 06/26/22 request to create an file with subcomponents of each probe as separate columns
# original output files in `design` contained only the full sequence of the probe

# options
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

# libraries
library(tidyverse)
library(cowplot)
library(fs)

# read the cache files with detailed probe information
# two version were published to our Gdrive
array_probes_v3 = readRDS('data/explore/array_probes_v3.rds')
array_probes_v4 = readRDS('data/explore/array_probes_v4.rds')

# read lists of previously created probes for comparison
v3_probes = read_tsv('v3_12092/array_probes.tsv')
v4_probes = read_tsv('v4_121321_30bp/array_probes.tsv')

# check
# v4_probes_check = read_tsv('design/array_probes.tsv')
# all_equal(v4_probes, v4_probes_check) v4 from Gdrive is same as version on Github
# all_equal(v4_probes, v3_probes) v3 is older

# check that the .rds files contain correspond to the right previously exported .tsv
# v4
array_probes_v4 %>%
	anti_join(v4_probes %>% distinct(organism, id))
v4_probes %>% distinct(organism, id) %>%
	anti_join(array_probes_v4)
# v3
array_probes_v3 %>%
	anti_join(v3_probes %>% distinct(organism, id))
v3_probes %>% distinct(organism, id) %>%
	anti_join(array_probes_v3)

# make probe list
probe_list = list(
	# v3 = list(seq_details = array_probes_v3, probes = v3_probes),
	v4 = list(seq_details = array_probes_v4, probes = v4_probes)
)
# NOTE: realized that v3 won't work, becaus the .rds file that I still have has 'small', 'medium', 'large' alleles
# means that the .rds file is outdate
# this likely happened because we added extra copies of probes to make even 200K
# I could probably fill the old .rds with added extra copies from the tsv, but it would be more work
# array_probes_v3 %>% unnest(probe_data) %>% distinct(allele)
# v3_probes %>% distinct(allele)

# make detailed sequence lists
# .x = probe_list[[1]]
array_probes_split = map(probe_list, function(.x) {
	# split into components
	array_probes_split = .x$seq_details %>%
		unnest(probe_data) %>%
		select(organism, id, motif, nrep_ref, allele, left_flank, str_seq, right_flank, filler_seq, var_context_seq, probe_seq) %>%
		mutate(str_seq = str_replace(var_context_seq, left_flank, '') %>% str_replace(right_flank, '')) %>%
		select(!var_context_seq)

	# check
	if (0) {
		array_probes_split %>%
			nest(data = !id) %>%
			slice_sample(n = 1) %>%
			unnest(data)
	}

	array_probes_split %>% semi_join(.x$probes, by = c('organism', 'id', 'allele'))
})

# check lenghts
all_equal(
	v4_probes %>% distinct(organism, id, allele),
	array_probes_split[['v4']] %>% distinct(organism, id, allele)
)

# write outputs
out_dirs = list(
	# v3 = 'v3_12092', 
	v4 = 'v4_121321_30bp'
)
walk(
	 # list('v3', 'v4'), 
	 list('v4'), 
	 function(vers) {write_tsv(array_probes_split[[vers]], path(out_dirs[[vers]], 'array_probes_split.tsv'))}
)
