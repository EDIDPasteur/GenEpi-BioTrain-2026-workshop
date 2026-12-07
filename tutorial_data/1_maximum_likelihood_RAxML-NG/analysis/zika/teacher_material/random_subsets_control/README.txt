Control for the downsampling: 5 random subsets of 150 sequences from ZIKA/alignment.fasta
(python random.seed(1..5); random.sample of the FASTA records), parsed with:
  raxml-ng --parse --msa randN.fasta --model GTR+G --prefix randN --seed 1 --threads 4
Predicted difficulty: 0.64, 0.64, 0.63, 0.62, 0.60  (original: 0.60; clustering-based downsampling: 0.38)
=> the drop in difficulty comes from removing near-identical sequences, not from having fewer taxa.
