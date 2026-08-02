"""
QUESTION 1: Extra residues in the library not in the BLOSUM table
=================================================================

When the code counts all residues in the library (build_expect_scores.py,
count_residues function), some residues are not in the standard 20 amino
acids used in the BLOSUM table (GAVLITSMCPFYWHKRDENQ).

EMPIRICAL EVIDENCE: Running the residue counter on uniprot_bit2.fasta
reveals that the extra residue found is X (2 occurrences). X represents
an unknown or unidentified amino acid. In larger databases like
uniprot_sprot.fasta, we would also expect to see:
- B (Asx): ambiguity between Aspartic acid (D) and Asparagine (N)
- Z (Glx): ambiguity between Glutamic acid (E) and Glutamine (Q)
- U (Sec): Selenocysteine, the 21st amino acid
- O (Pyl): Pyrrolysine, the 22nd amino acid

In UniProt entries, IUPAC ambiguity codes show when the experimental 
data does not provide an exact amino acid.

​​ANALYSES: After verifying with the blosum Python library, 
it appears to handle these ambiguity codes:

- B, Z, X, J yield a finite score (e.g., BLUMSUM62[X][A] = -1.0, BLOSUM62[B][A] = -2.0), 
which can be interpreted as an average/generic low scores.
- U, O yield negative infinity (-inf), resulting in significant issues when scoring 
alignments because an alignment will receive a 
score of -inf if it includes an U or an O, which completely disrupts the 
Smith-Waterman dynamic programming algorithm.

Impact on alignment: ambiguous residues (B, Z, X) score poorly because
their substitution scores are diluted averages. This slightly reduces
alignment scores but is biologically appropriate since we have less
certainty about these positions. However, U and O returning -inf is a
bug-like behaviour that could produce incorrect results.

Regarding the random alignment simulation: we should NOT remove these
residues, as doing so would introduce bias. The simulation models the
null distribution of alignment scores from the actual database. If we
remove ambiguous residues from the simulation but they remain in the
real search, the null distribution will not accurately represent the real
scoring behaviour. The Gumbel distribution parameters (K and lambda)
must be estimated from data that faithfully reflects the true database
composition. However, for U and O (which return -inf), a case could be
made for removing these very rare residues since their -inf scores
would distort the simulation. The best approach would be to replace
U with C (selenocysteine is chemically similar to cysteine) and O with
K (pyrrolysine is a lysine derivative) before running the simulation.


QUESTION 2: Internal repeat structures in proteins
===================================================

Many proteins contain internal tandem repeats or domain repeats (e.g.,
ankyrin repeats, WD40 repeats, leucine-rich repeats). In a standard
BLAST search, these repeats create specific challenges.

When a protein with internal repeats is used as the query, the BLAST
word-matching step (create_seq_word_dict.py) will generate words that
appear multiple times at different positions in the query. The word
dictionary stores all these positions. When scanning a database entry
that also contains repeats, many word hits will occur.

 Blast101 code (blast_101_search.py, process_blast function) searches 
 for sets of word hits that lie on the SAME diagonal (this is monitored 
 on line 192, in which it checks for equality of position differences) 
 from one another USING max_extension_length (using a default of 40 
 residues as on line 196). Since repeats are evenly distributed at 
 repeating intervals (matching word pairs will appear multiple times based 
 upon their repeat unit's length), different copies of a repeat will create 
 HITS (word hits) on different diagonals (e.g. repeat unit of ID N will match 
 with repeat unit of ID M at A different diagonal OFFSET). Therefore, because 
 of the behavior described above, BLAST will seek out distinct units of a 
 repeat as individual MODERATE-SCORING HSPs, rather than discovering the 
 combination of all repeats into one entire repeat structure.

We can improve our capability of finding conserved repeats by:

1. EXCEEDING the maximum possible extension length of 40. Generally speaking,
   repeat units will range in size between 20-40 residues in length (for example,
   the mean size of ankyrin repeats is approximately 33 amino acids); since by extending
   further in the diagonal we are capturing more of the repeated region within a single
   HSP.

2. ADDING THE GAPPED BLAST EXTENSION to the code; i.e., currently, there is only a lone
   ungapped diagonal extension from our current code. However, by adding a gapped
   extension (using Smith-Waterman in the HSP region) it could span across repeat
   boundaries since very small insertions or deletions are separating the repeat units.

3. INTRODUCE SUM STATISTICS (similar to actual BLAST); after obtaining multiple HSPs
   for each subject sequence, all HSPs found for the same subject should be combined for
   formal statistical testing as done by BLAST. The Blast101 implementation
   contemplates this by issuing a single final Smith-Waterman alignment on the 'best'
   after obtaining all HSPs (print_final_results, line 238); this effect will result in
   obtaining 'best local alignment' encompassing multiple repeat units. However, since
   the original ranking using HSP score by BLAST does not allow for many repeat
   sequences having a HSP, these should be ranked higher.

4. USE A PROFILE OR POSITION SPECIFIC SCORING MATRIX (PSSM) TO BUILD REPEATED
   COPIES; we would utilize a position specific scoring matrix as used by PSI-BLAST vs.
   single sequence thus creating an ideal way to detect degenerately repeated sequences
   that have diverged between copies.

QUESTION 3: Clustering the database to speed up the search
==========================================================

Groups of closely related sequences are clustered together, and each 
group is assigned a representative. This is done efficiently using programs 
such as CD-HIT or MMseqs2. The search has two stages: First against only 
representative sequences and then, for significant matches, against all 
members of the cluster.

By clustering the Swiss-Prot database (~572,970 sequences) at 90% identity, 
we can create representative sets that would be only 30-40% as large as the 
original (2-3x speedup) during the initial search phase. This affects the 
number of iterations in process_fasta_file.py (i.e., the main bottleneck) 
because it's reading through the entire database sequentially and scoring each sequence.

However, this strategy introduces several problems:

1. Sensitivity loss for remote homologs: if a query has genuine but
   moderate similarity to a database sequence, and that sequence's
   cluster representative is slightly more divergent from the query,
   the initial search may fall below the significance threshold. The
   true hit would be missed entirely. This is critical for remote
   homology detection (< 30% identity), which is precisely where BLAST
   is most valuable.

2. When dealing with remote homologs, if the query has genuine but 
   moderate similarity to one of the database sequences and the representative 
   of that cluster (the most representative member of the cluster) is slightly 
   more divergent from the query than what the cutoff for BLAST is, the query 
   will not be returned (as a "hit") in the search results. This is especially 
   important for detection of remote homologs (3-30% identity) because this is 
   where BLAST excels the most.

3. Word-matching heuristics are affected by the Blast101 word dictionary 
   (generated via the create_seq_word_dict.py script) requiring exact k-mer matches. 
   For a 4 letter word, a single residue difference means no match for the original word. 
   If the representative does not differ from the members of the cluster in the same 
   position(s) where the query's words match, the match(es) are discarded. The neighbour 
   word expansion (using the expand_to_similar function and tscore_sim threshold of 15) 
   provides some mitigation to this effect; however, the only substitutions covered in 
   the neighbour expansion are the single-residue substitutions with high BLOSUM scores.

4. Statistical calibration: E-value calculations depend on the effective
   database size (current_library_size and current_library_seq_count in
   settings.ini). With clustering, using the representative count would
   underestimate the search space, making E-values appear too significant.
   Using the original count would be more accurate but doesn't reflect
   the actual number of comparisons performed.

5. Missing precise placements when the number of 'hits' per cluster appeared 
   to be too close due to minor differences in the scores generated for each ‘hit’ 
   (also called 'representative’). Ultimately, there will be eventual rankings that 
   lose some detail of distinction amongst closely related ‘hits’.

In summary, clustering trades sensitivity for speed. For the Blast101
application with Swiss-Prot (~570K sequences), search times are already
manageable (minutes to hours depending on the search mode), so the
sensitivity trade-off may not be justified. For much larger databases
(UniRef100 with >300 million sequences), clustering becomes practically
essential, and databases like UniRef90/UniRef50 are explicitly designed
for this purpose, accepting the sensitivity trade-off.
"""

#  Empirical evidence code (run this to reproduce the findings)
def demonstrate_extra_residues():
    """Count residues in the database and test BLOSUM handling."""
    import programme_settings
    programme_settings.read()

    valid = set("ACDEFGHIKLMNPQRSTVWY")
    counts = {}

    db = programme_settings.settings["DEFAULT"]["database"]
    print("Scanning database: %s" % db)

    with open(db, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                continue
            for c in line.upper():
                counts[c] = counts.get(c, 0) + 1

    print("\nAll residues found:")
    for k in sorted(counts.keys()):
        label = "STANDARD" if k in valid else "*** EXTRA ***"
        print("  %s: %8d  %s" % (k, counts[k], label))

    extra = {k: v for k, v in counts.items() if k not in valid}
    print("\nExtra (non-standard) residues: %s" % extra)

    # Test BLOSUM handling
    import blosum as bl
    dist = bl.BLOSUM(62)
    print("\nBLOSUM62 handling of ambiguous codes:")
    for code in ['B', 'Z', 'X', 'U', 'O', 'J']:
        try:
            val = dist[code]['A']
            print("  BLOSUM62[%s][A] = %s" % (code, val))
        except (KeyError, TypeError) as e:
            print("  BLOSUM62[%s][A] -> ERROR: %s" % (code, e))


if __name__ == "__main__":
    print(__doc__)
    print("=" * 70)
    print("  Running empirical evidence code...")
    print("=" * 70)
    demonstrate_extra_residues()
