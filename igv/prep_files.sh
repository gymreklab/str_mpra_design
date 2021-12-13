#!/bin/bash

# config


igv zcat hg38.hipstr_reference.bed.gz | head | awk '{print $1,$2,$3,$6"_"$7}' OFS='\t'
igv zcat hg38.hipstr_reference.bed.gz | head | awk '{print $1,$2,$3,$6"_"$7}' OFS='\t'

rawgit_url='https://raw.githubusercontent.com'
ref_files=(hg38 = list(dir = 'HipSTR-Tool/HipSTR-references/master/human', 
file = 'hg38.hipstr_reference.bed.gz'), 
mm10 = list(dir = 'HipSTR-Tool/HipSTR-references/master/mouse', 
file = 'mm10.hipstr_reference.bed.gz'))

