This workflow uses a sliding window appraoch to investigate RNA folding in the 5'UTR, with and without an exon skipping event.

RNA sequence is determined from MANE, parameters such as target exon are changable in the config.

Once the sequence, with or without an exon skip, is determined from MANE, this workflow runs RNA fold, a ViennaRNA Package:
Ronny Lorenz, Stephan H. Bernhart, Christian Höner zu Siederdissen, Hakim Tafer, Christoph Flamm, Peter F. Stadler, and Ivo L. Hofacker. ViennaRNA package 2.0. Algorithms for Molecular Biology, 6(1):26, 2011. doi:10.1186/1748-7188-6-26.
I.L. Hofacker, W. Fontana, P.F. Stadler, L.S. Bonhoeffer, M. Tacker, and P. Schuster. Fast folding and comparison of RNA secondary structures. Monatshefte für Chemie/Chemical Monthly, 125(2):167–188, 1994. URL: https://www.academia.edu/download/48689421/Fast_Folding_and_Comparison_of_RNA_Secon20160908-13624-1yg70az.pdf.

Position of stemloops are summarised as a tsv.