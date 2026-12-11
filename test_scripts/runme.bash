#!/bin/bash -e

if [ x$circuclust == x ] ; then
	if [ -s ../bin/circuclust ] ; then
		circuclust=../bin/circuclust
	else
		circuclust=`which circuclust`
	fi
fi

mkdir -p ../test_output
cd ../test_output

# test1.fa is an arbitrary nt sequence
# test.fa is a set of rotated and/or revcomp'd versions of test1
# 	they should all cluster together
#	when rotated and oritented they should all be identical to test1

$circuclust \
  -cluster ../test_data/test.fa \
  -id 0.9 \
  -tsvout test_cluster.tsv \
  -alnout test_cluster.aln

$circuclust \
  -search ../test_data/test.fa \
  -db ../test_data/test1.fa \
  -rotated test_rotated.fa \
  -tsvout test_search.tsv \
  -alnout test_search.aln

# Deltavirus.fna is 860 Deltavirus genomes, ~1.7kb
$circuclust \
  -cluster ../test_data/Deltavirus.fna \
  -id 0.9 \
  -tsvout Deltavirus_cluster.tsv \
  -centroids Deltavirus_centroids.fa

# All-vs-all by k-mer index search, skipping self-hits
$circuclust \
  -search ../test_data/Deltavirus.fna \
  -db ../test_data/Deltavirus.fna \
  -id 0.9 \
  -maxaccepts 4 \
  -maxrejects 32 \
  -noself \
  -tsvout Deltavirus_search.tsv
