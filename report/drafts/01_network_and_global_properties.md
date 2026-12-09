# Task 1. The biological network

**Biological problem.** Most proteins work by binding other proteins. The complete set of these contacts is the interactome. We ask how the human interactome is organised: which proteins are central, which ones connect different processes, which ones work in groups, and which contacts may still be missing.

**Dataset.** We use the human protein-protein interaction network of Agrawal, Zitnik and Leskovec [1], distributed by SNAP as PP-Pathways. It gathers physical interactions from 15 databases, supported by experiments.

**Graph model.** We represent it as a graph $G = (V, E)$.

| Element | In our network |
|---|---|
| Vertices $V$ | Proteins, each identified by the NCBI Entrez ID of its gene |
| Edges $E$ | Physical interactions reported by experiments |
| Direction | Undirected: if A binds B, then B binds A |
| Weights | Unweighted: an interaction is either reported or not |

Using genes as vertices means that all the variants of a protein made from one gene are the same vertex. An unweighted edge also says nothing about how strong a contact is, or in which tissue it happens.

**Meaning of the edges.** An edge can be a stable contact inside a complex, a short contact in which one protein modifies another, or a signalling contact. Joining two proteins does not tell us that one activates or blocks the other.

**Cleaning.** The file matches the figures published by SNAP (21,557 vertices and 342,353 edges). When we looked up the IDs at NCBI, however, 4,085 vertices (18.9%) belonged to other species, mainly mouse, yeast and rat, and to viruses such as HIV-1. No edge joins two of them, so their neighbourhoods are incomplete by construction. We kept the human proteins, merged 98 IDs that NCBI had replaced, and removed 809 vertices that NCBI does not classify as protein genes (RNA genes, pseudogenes, withdrawn and unknown entries). We also removed self-loops and the 67 vertices left without edges. The result has **16,508 proteins and 310,040 interactions**.

# Task 2. Global properties

| Property | Value |
|---|---|
| Vertices $n$, edges $m$ | 16,508, 310,040 |
| Density $D = 2m/(n(n-1))$ | 0.0023 |
| Degree: mean, median, maximum | 37.6, 15, 2,083 (APP) |
| Connected components | 6; the largest has 16,495 vertices (99.9%) |
| Average distance | 3.07 ± 0.02 (estimated) |
| Diameter | between 8 and 10 (bounds) |
| Average clustering, transitivity | 0.137, 0.126 |
| Degree assortativity | −0.050 |
| Modularity (Louvain) | 0.378–0.388 over ten seeds |

Distances, clustering, assortativity and modularity refer to the largest component.

To know which values are noteworthy, we built five random networks in which every protein keeps its degree but its partners are shuffled (Figure 3). A value that changes after shuffling depends on *who* interacts with whom, not only on *how many* partners each protein has.

**Density.** Only 0.23% of the possible edges exist, so the graph is sparse. Each protein binds a small, specific set of partners. Part of the sparsity is also missing data, because not every pair has been tested.

**Degree distribution** (Figure 1). Half of the proteins have 15 partners or fewer, while the top 1% hold 13.6% of all edge ends. In a random network with the same mean, a protein with more than 100 partners would be practically impossible. The distribution is heavy-tailed. We do not call it scale-free: that needs a formal test, and Broido and Clauset found that few real networks pass it [2]. Degree is also affected by how often each protein has been studied [3].

**Connected components.** Nearly all proteins are connected. The five small components are specialised groups: the sweet and umami taste receptors (TAS1R1–3), urotensins and their receptor (UTS2, UTS2B, UTS2R), the SCUBE proteins, ARTN with its receptor GFRA3, and CLEC2A with KLRF2. They are probably isolated because few of their interactions have been recorded, not because they act alone.

**Distance and diameter** (Figure 2). Two proteins are about three steps apart, and 98.5% of pairs are within four. The shuffled networks give a similar value (2.95), so the degrees alone, hubs included, explain the short distances. This suggests that a perturbation can reach most of the network in a few steps. It is only a possibility: a path in the graph is not necessarily a signal in the cell, since its proteins may never be present together.

*Why sampling is valid.* Exact distances need a BFS from each of the 16,495 vertices, with total cost $\Theta(n(n+m))$. We ran BFS from 1,000 random vertices. Each one gives its exact distance to all the others, so their mean is an unbiased estimate, and the 95% margin is only ±0.02. For the diameter, the longest distance found is a lower bound (8). Twice the smallest eccentricity found is an upper bound (10), because any two vertices can be joined through that central vertex.

**Clustering.** The average clustering is 0.137, three times the shuffled value (0.047). Two partners of a protein tend to bind each other, as expected for proteins that work in complexes. Some experiments add to this, because they report all proteins of a purified complex as interacting.

**Assortativity.** It is slightly negative (−0.050): hubs tend to bind proteins with few partners. The shuffled networks give almost the same value (−0.056), so it follows from the degrees and we do not give it a biological meaning.

**Community structure.** Modularity is 0.38, against 0.12 in the shuffled networks. The interactome is divided into groups that interact more among themselves. Analysis C tests whether these groups match known complexes and pathways.

**Summary.** Sparsity and short distances follow mainly from the degrees. Clustering and communities do not, so they are where the biological organisation shows.

# References

1. Agrawal M, Zitnik M, Leskovec J. Large-scale analysis of disease pathways in the human interactome. *Pacific Symposium on Biocomputing* 23:111–122 (2018).
2. Broido AD, Clauset A. Scale-free networks are rare. *Nature Communications* 10:1017 (2019).
3. Schaefer MH, Serrano L, Andrade-Navarro MA. Correcting for the study bias associated with protein–protein interaction measurements reveals differences between protein degree distributions from different cancer types. *Frontiers in Genetics* 6:260 (2015).
