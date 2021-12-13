#!/bin/bash

# config

# default case
bedtools closest -D 'a' -a a.bed -b b.bed | column -t

# ties
bedtools closest -D 'a' -t 'all' -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'first' -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'last' -a a.bed -b b.bed | column -t | egrep tie

# iu/id (simply ignores all upstream or downstream features - predictable)
bedtools closest -D 'a' -iu -a a.bed -b b.bed | column -t
bedtools closest -D 'a' -id -a a.bed -b b.bed | column -t

# id with ties (ties no longer applies because one half is ignored)
bedtools closest -D 'a' -t 'all'   -id -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'first' -id -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'last'  -id -a a.bed -b b.bed | column -t | egrep tie

# fu/fd (behaves like the inverse of iu/id)
bedtools closest -D 'a' -fu -a a.bed -b b.bed | column -t | egrep mult
bedtools closest -D 'a' -fd -a a.bed -b b.bed | column -t | egrep mult

# fu with ties (ties are ignored here because either upstream or downsream are ignored)
bedtools closest -D 'a' -t 'all'   -fu -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'first' -fu -a a.bed -b b.bed | column -t | egrep tie
bedtools closest -D 'a' -t 'last'  -fu -a a.bed -b b.bed | column -t | egrep tie

## what happens if there are multiple features in B same distance from A

# base case
bedtools closest -D 'a' -t 'all'   -a mult_ties_a.bed -b mult_ties_b.bed | column -t

# fu
# have to be careful here becuase first/last is relative to reference
bedtools closest -D 'a' -fu -t 'all'   -a mult_ties_a.bed -b mult_ties_b.bed | column -t
bedtools closest -D 'a' -fu -t 'first' -a mult_ties_a.bed -b mult_ties_b.bed | column -t
bedtools closest -D 'a' -fu -t 'last'  -a mult_ties_a.bed -b mult_ties_b.bed | column -t

# fd
bedtools closest -D 'a' -fd -t 'all'   -a mult_ties_a.bed -b mult_ties_b.bed | column -t
bedtools closest -D 'a' -fd -t 'first' -a mult_ties_a.bed -b mult_ties_b.bed | column -t
bedtools closest -D 'a' -fd -t 'last'  -a mult_ties_a.bed -b mult_ties_b.bed | column -t

# if we have multiple strs near a TSS
# more interested in upstream if upstream and downstream are equally close
# however this is unlikely to happen that two STRs will be equi-distant from TSS
# what if downstream is 10 bp away, but upstream is 50 bp away, do we still prioritize upsream?
# could find closest, then find second closest and check the distance and directionality
