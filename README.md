MARS-Turbo: Optimized Multiple Circular Sequence Alignment for Cyclic Peptide Motif Discovery
===


<b>Description</b>: A cyclic molecule — a head-to-tail (H2T) cyclized peptide, or a mitochondrial, viroid, or viral genome — can be linearised at any of its residues, and the choice is a modelling convention rather than a property of the molecule. Standard multiple sequence alignment assumes the left- and right-most positions are meaningful, so applying it directly to arbitrarily-linearised circular sequences misaligns homologous positions. Multiple circular sequence alignment (MCSA) restores correctness by additionally choosing, for each input sequence, a rotation (cyclic shift) that yields a lower-distance alignment.

The leading MCSA heuristic, MARS, was tuned for the genomic regime (a few tens of long sequences) and becomes prohibitively slow on the cyclic peptide library regime (hundreds to thousands of shorter sequences). This fork engineers MARS to scale to peptide libraries while preserving output quality, adding quality-preserving optimisations and a multi-core and SIMD backend. On a library of 1,000 H2T cyclized peptides of length 18 targeting the oncoprotein MDM2, the recommended preset recovers the same motif as the original implementation while running over 650× faster (~1.4 s vs ~942 s), and yields one to two orders of magnitude of end-to-end speedup on scaled benchmarks.

<b>Original implementation</b>: This is an optimised fork of MARS by L. A. K. Ayad and S. P. Pissis. The default build reproduces the original MARS output exactly (`-Q 0`); the optimisations ship behind opt-in quality presets.

<b>Citation</b>
```
L. A. K. Ayad, S. P. Pissis
MARS: improving multiple circular sequence alignment using refined sequences
BMC Genomics, vol. 18, no. 1, 2017, pp. 86.
```

<b>Recommended usage</b>: Use the library-scale preset <b>-Q 1</b>, which drops a redundant refinement step and uses a faster guide tree. It is the recommended default, keeping alignment quality within ~1% of the original on large genomes. The presets are:

- `-Q 0` — original MARS (best quality, slowest).
- `-Q 1` — safe speedups; the recommended default for cyclic peptide libraries.
- `-Q 2` — balanced; adds reference-based rotation recovery.
- `-Q 3` — fastest; minimal references, may slightly loosen quality for short, highly-divergent inputs.
- `-T p` — number of OpenMP threads (parallel output is bit-identical to single-thread).

<b>INPUT</b>: A set of sequences in FASTA format (`-i`). Typical inputs include H2T cyclic peptide libraries or circular DNA/RNA genomes. <b>OUTPUT</b>: The set of refined (cyclically shifted) sequences in FASTA format (`-o`), to be fed to your preferred MSA program (e.g. Clustal Omega).

```
 Usage: mars <options>
 Standard (Mandatory):
  -a, --alphabet              <str>     'DNA' for nucleotide  sequences  or 'PROT' for protein  sequences.
  -i, --input-file            <str>     MultiFASTA input filename.
  -o, --output-file           <str>     Output filename with rotated sequences.
 Optional:
 Cyclic Edit Distance Computation.
  -m, --method                <int>     0 for heuristic Cyclic Edit Distance (hCED) - Faster but less accurate. 
                                        1 for branch and bound method - (Only suitable for sequences <20,000bp).
					Slower but exact. Default: 0.
  -q, --q-length              <int>     The q-gram length for method hCED. Default: 5.
 Refinement Parameters. 
  -l, --block-length          <int>     The length of each block. Default: sqrt(seq_length).
  -P, --refine-blocks         <dbl>     Refine the rotations by aligning P blocks of the ends. Default: 1.
 Gap Penalties.
  -O, --gap-open-seq          <int>     Gap open penalty in pairwise block alignment. Default: -10.
  -E, --gap-extend-seq        <int>     Gap extension penalty in pairwise block alignment. Default: -1.
  -U, --gap-open-pro          <int>     Gap open penalty in alignment of profiles. Default: -10.
  -V, --gap-extend-pro        <int>     Gap extension penalty in alignment of profiles. Default: -1.
 Number of threads.
  -T, --threads               <int>     Number of threads to use. Default: 1. 
 Speed optimisation (method 0 only; off by default, original behaviour unchanged).
  -Q, --quality               <int>     Speed-optimisation preset (recommended). Default: 0.
                                        0 = original MARS (best quality, slowest).
                                        1 = safe speedups (drop redundant refinement + fast guide tree).
                                        2 = balanced (adds q-gram reference reduction; see known limitation below).
                                        3 = fastest (minimal references; may slightly loosen quality for
                                            short, highly-divergent inputs).
                                        Individual flags below override the preset when given after -Q.
  -N, --no-refine             (flag)    Skip the pairwise refinement (quality-preserving).
  -G, --qgram-refs            <int>     Compute q-gram only vs R reference seqs and derive the rest. R=0 off; try 5.
  -g, --guide-tree            <int>     Guide-tree method. 0 = Neighbor-Joining (default), 1 = UPGMA (faster).
```

<b>Example</b> (cyclic peptide library):
```
$ ./mars -a PROT -i IN.fasta -o OUT.fasta -q 3 -l 6 -P 1 -Q 1
```

<b>Known limitation — landmark approximation (`-Q 2`, `-Q 3`, `-G R`)</b>: These presets replace the all-pairs initial comparison with comparisons against R reference sequences and derive every other pair's rotation and distance from them: the rotation is the circular median of the R reference-derived candidate differences, and the distance is the Euclidean distance between the R-dimensional reference-distance vectors. The derivation reads and overwrites the shared pairwise matrix <i>in place</i>: a later pair can read reference entries that an earlier pair already replaced with derived values, so the estimates depend on the order of derivation and are not computed from a frozen snapshot of the q-gram alignments. Consequences: (i) the estimated rotations need not be transitive even when the sequences share a true common frame (a median of pairwise candidate differences is not generally the difference of independently chosen medians); (ii) estimated distances and rotations can differ from those a snapshot-based derivation would produce, and the guide tree and final rotations inherit that difference; (iii) the magnitude of this effect has not been measured — isolating it would require a controlled snapshot-vs-live ablation. Running the derivation serially avoids data races but does not remove this dependency. Presets `-Q 0` and `-Q 1` (the latter the recommended default) do not use the landmark approximation and are unaffected; landmark presets are not recommended for short, highly-divergent peptide libraries. The manuscript's Supplementary stage-1 algorithm and dependency note document the same limitation and the measured quality trade-offs of these presets.

<b>Build instructions</b>: This requires a C++ compiler, cmake, and the libraries sdsl-lite and SeqAn.
```
$ ./pre-install.sh        # installs sdsl-lite + SeqAn
$ make                    # default AVX2/FMA build
$ ./mars -h
```
On macOS (clang), install libomp first: `brew install libomp`. A portable scalar fallback is available with `make NOAVX=1` (no SIMD; otherwise bit-identical).

<b>License</b>: GNU GPLv3 License; Copyright (C) 2016 Lorraine A.K. Ayad and Solon P. Pissis.
