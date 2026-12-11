# circuclust

Circular alignment and clustering of nt sequences.

all-vs-all circular global alignment of query-vs-database:

<pre>
  circuclust -search query.fa \
	-db db.fa \
	-alnout alignments.txt \
	-tsvout hits.tsv
</pre>

This aligns every query to every database sequence, which is slow for large inputs.
Giving any of `-id`, `-maxaccepts` or `-maxrejects` selects a much faster k-mer index search, which is not exhaustive:

<pre>
  circuclust -search query.fa \
	-db db.fa \
	-id 0.9 \
	-maxaccepts 4 \
	-maxrejects 32 \
	-tsvout hits.tsv
</pre>

Options for `-search` with the k-mer index:

* Database sequences are tried in order of decreasing number of 8-mers shared with the query, on the strand sharing more.
* `-id F` reports only alignments with fractional identity >= F. Without `-id`, every alignment is accepted, so `-maxaccepts N` reports the N database sequences sharing most 8-mers.
* `-maxaccepts N` stops a query's search after N accepted alignments (default 1, 0 = no limit).
* `-maxrejects N` stops a query's search after N failed alignments (default 8, 0 = no limit).
* `-fulldp`, `-trust_narrow_minl`, `-hsp_minscore` and `-hsp_minfrac` are as for `-cluster`, and apply if `-id` is given.
* Hits are written in query order, by decreasing identity for each query.

Options for both methods:

* `-tsvout FILE` writes tab-separated fields: `H`, query label, target label, percent identity, start, strand. Start is the 0-based position in the query (reverse-complemented if strand is -) which aligns to the start of the target. A query without hits has one record with `N`, the query label and `.` in the other fields.
* `-noself` skips pairs where the query and database labels are identical, without aligning them. Use it when comparing a file to itself. Skipped pairs do not count towards `-maxaccepts` or `-maxrejects`.
* `-threads N` sets the number of threads (default: one per core, maximum 10).

`-align` is a deprecated alias for `-search`. Its `-tsvout` keeps the original format: query label, target label, start, strand, percent identity, with no records for queries without hits.

Both sequences are treated as circular: identity does not depend on where they were cut to make the linear sequences in the input. For this, both are cut in the middle of a long exact match before they are aligned. Only if there is no match which is too long to be due to chance, the query is doubled and aligned to the linear target instead.

Cluster using UCLUST algorithm with circular global alignment.
  Input is sorted by decreasing length before clustering (ties keep input order),
  both plus and minus strands are checked,
  minimum fractional identity is specified by -id option:

<pre>
  circuclust -cluster seqs.fa \
 	-id 0.9 \
	-fastaout centroids.fa \
	-tsvout hits.tsv
</pre>

Options for `-cluster`:

* `-maxaccepts N` stops a query's search after N centroids with identity >= `-id` have been found (default 1, 0 = no limit). The query is assigned to the one with highest identity. Larger values give better assignments but are slower.
* `-maxrejects N` stops a query's search after N failed alignments (default 8, 0 = no limit).
* `-fulldp` uses full dynamic programming for every alignment. By default, k-mer seeds are used to skip pairs that cannot reach `-id` and to restrict alignments to a band around the seeded diagonals, falling back to full DP when the band may not contain the optimal alignment.
* `-rotated FILE` writes every clustered input sequence to FASTA in processing order (decreasing length, ties in input order). Centroids are written as input (or as rotated by `-rotate_longorf`) with `centroidN;` appended to the label (N = 1-based cluster number). Members are rotated, and reverse-complemented if they hit on the minus strand, to start where they align to the start of their centroid, with `memberN;rotated=P;strand=S;pctid=X;` appended (P = 0-based position in the input sequence of the first letter written, S = + or -, X = percent identity to the centroid).
* `-rotate_longorf` rotates each centroid to start at its longest ORF, reverse-complementing it if the ORF is on the minus strand.
* `-trust_narrow_minl L` (default 5000): for queries of length >= L, a reject from the narrow band is final, skipping the wider band and full DP. About 2x faster on long sequences at low `-id`, at the cost of occasionally missing a hit whose alignment leaves the narrow band (e.g. a large indel). 0 = never.
* `-hsp_minscore S` (default 30) and `-hsp_minfrac F` (default 0.04): HSP filter. Exact-match seeds are extended without gaps (+1/-1, X-drop); a candidate is rejected without alignment if its best HSP scores below max(S, F x query length). Thresholds are scaled down for `-id` below 0.7 and off at 0.5. 2-6x faster in tests at `-id` 0.7-0.9 with ~0.01% of hits lost (all near the `-id` threshold). Set both to 0 to disable.
* `-threads N` sets the number of threads (default: one per core, maximum 10). On small inputs, fewer threads (e.g. 8-32) may be faster.

Rotate all sequences to match the first sequence in the file, reverse-complementing if needed:

<pre>
  circuclust -rotate seqs.fa \
	-output rotated.fa
</pre>

The first sequence is written unchanged. With `-rotate_longorf`, it is first rotated to start at its longest ORF (from an ATG up to a stop codon), and the others are rotated to match.

### Testing
`test_scripts/stress_test.py` (Python 3, no other dependencies) generates synthetic sequences for which the correct answer is known, runs `bin/circuclust` and validates all of its output. Data are reproducible from `--seed`; use `--runs N` for N different seeds, `--list` for a description of the tests and of known issues.

### Download pre-compiled binaries
Go to **Releases** at the github project home [https://github.com/rcedgar/circuclust/releases](https://github.com/rcedgar/circuclust/releases "https://github.com/rcedgar/circuclust/releases").

### Compile from source
Linux: The gcc compiler and make are required. Clone / download the repository, go to the `src/` sub-directory and type `make`. If successful, the binary will be in the `bin/` sub-directory.

Windows / Visual Studio: Load and build the `circuclust.sln` solution file.

Mac and Windows Cygwin: The Linux Makefile should work more or less, not tested so some tweaking may be needed.
