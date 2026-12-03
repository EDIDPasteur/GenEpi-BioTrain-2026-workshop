library(NELSI)
library(phangorn)

tr <- rtree(20)
tr$tip.label <- paste(tr$tip.label, 1990 + round(all.node.times(tr, tipsonly = T), 3), sep = "_")
plot(tr)

phylogram <- tr
phylogram$edge.length <- phylogram$edge.length * 0.005
seq <- as.DNAbin(simSeq(phylogram, l = 1000))

length(seg.sites(seq))
write.dna(seq, file = "toy_data.fasta", format = "fasta", nbcol = -1, colsep = "")


