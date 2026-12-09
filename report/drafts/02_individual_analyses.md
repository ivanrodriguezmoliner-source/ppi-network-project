# Task 3. Individual analyses

All four analyses use the largest component (16,495 proteins, 310,032 interactions). Three external sources help to interpret them: the 684 core-essential genes CEG2, which human cell lines need in CRISPR screens [1] (678 are in our network); Reactome pathways and EBI Complex Portal complexes; and BioGRID release 5.0.264, to see which interactions have been reported since.

## Analysis A. Degree and eigenvector centrality

*Question: which proteins are the hubs of the human interactome?*

**Explanation.** Degree centrality is the fraction of the other vertices adjacent to $v$: $C_D(v) = \deg(v)/(n-1)$. Eigenvector centrality also looks at who the neighbours are: $x_v = \frac{1}{\lambda}\sum_{u \in N(v)} x_u$, so a protein scores high if its partners score high.

**Objective and computational characteristics.** Degree measures local connectivity and costs $\Theta(n+m)$. Eigenvector centrality measures how close a protein is to the dense core of the network. It is computed by power iteration: each vertex repeatedly takes the sum of its neighbours' scores, at $\Theta(n+m)$ per iteration, until the scores stop changing.

**Biological justification.** In yeast, deleting a highly connected protein is more likely to be lethal [2]. We test whether human hubs are also enriched in essential genes.

**Application.** We ranked all proteins by both measures (Figure 4) and called the top 1% by degree hubs (165 proteins, degree 340 or more).

| Protein | Degree (rank) | Eigenvector rank | Interactions in two or more papers |
|---|---|---|---|
| APP | 2,083 (1) | 116 | 15% |
| NTRK1 | 1,962 (2) | 1 | 6% |
| ELAVL1 | 1,847 (3) | 15 | 7% |
| XPO1 | 1,233 (4) | 88 | 9% |
| CUL3 | 1,195 (5) | 2 | 56% |
| TP53 | 960 (10) | 56 | 46% |

**Graph interpretation.** The two measures agree overall (Spearman 0.88), but share only 7 of their top 20. Having many partners is not the same as being in the core. KRTAP10-3 has 454 partners and is 1,925th by eigenvector, because its partners have few partners themselves. DHX9 has 509 and is 4th, because it is surrounded by other hubs.

**Biological interpretation.** Essential genes concentrate among hubs: 24.8% of hubs are core-essential, against 4.1% of all proteins ($p = 4\times10^{-21}$, hypergeometric test). The share grows from 0.4% in the lowest degree decile to 18.2% in the highest. Eigenvector separates essential genes slightly better than degree (AUC 0.85 against 0.82).

The top of the ranking needs care. Most NTRK1 interactions appear in a single paper, and one mass-spectrometry study of this receptor contributes 1,928 interactions to BioGRID [3]. Degree also grows with how often a protein is tested [4]. If we count only interactions reported in two or more papers, CUL3 and TP53 come first. We consider these two the best-supported hubs. Being a hub does not make a protein essential: neither APP, NTRK1, CUL3 nor TP53 is in the core-essential set.

## Analysis B. Betweenness centrality

*Question: which proteins are bottlenecks between pathways?*

**Explanation.** Betweenness is the share of shortest paths that pass through a vertex: $C_B(v) = \sum_{s \neq v \neq t} \frac{\sigma_{st}(v)}{\sigma_{st}}$, where $\sigma_{st}$ is the number of shortest paths between $s$ and $t$, and $\sigma_{st}(v)$ those that go through $v$. We report it normalised, between 0 and 1.

**Objective and computational characteristics.** It finds the vertices that connect distant parts of the network. Brandes' algorithm runs a BFS from each vertex, and then goes back along the shortest paths adding up each vertex's share. The total cost is $\Theta(n \cdot m)$ in our connected graph, so we used only a random sample of starting vertices, an established approximation [9].

*Why sampling is valid.* Each starting vertex contributes one term of the sum, so a random sample estimates the total. We ran four independent batches of 2,000 vertices and averaged them. Two batches share 43–47 of their top 50 proteins, and their complete rankings have a Spearman correlation of 0.97. The estimates of proteins with few partners are less precise, so we do not interpret them one by one.

**Biological justification.** A protein that lies on many shortest paths may link different processes. In yeast, bottlenecks tend to be essential [8], and we test it in human.

**Application.** Following the idea in [8], we called hubs the top 20% by degree and bottlenecks the top 20% by betweenness (Figure 5). The highest values are APP (0.087), ELAVL1 (0.065), NTRK1 (0.040), XPO1 (0.022) and GRB2 (0.021).

| Class | Proteins | Median degree | Core-essential |
|---|---|---|---|
| Hub and bottleneck | 2,521 | 104 | 12.9% |
| Hub, not bottleneck | 778 | 64 | 13.0% |
| Bottleneck, not hub | 778 | 33 | 1.7% |
| Neither | 12,418 | 9 | 1.9% |

**Graph interpretation.** The top 1% of proteins hold 42% of all betweenness, so shortest paths are concentrated in few vertices. Betweenness follows degree closely (Spearman 0.91), so most bottlenecks are hubs. Part of the value of the first ones comes from proteins with a single partner: APP is the only connection of 74 proteins.

**Biological interpretation.** XPO1 and NXF1, two of the main bottlenecks, are core-essential, and their interactions are spread over several communities. But being a bottleneck does not by itself point to essential genes. Non-hub bottlenecks are no more essential than ordinary proteins (1.7% and 1.9%). Among hubs of similar degree, those that are *not* bottlenecks are more often essential in all five groups (for example, 10% against 4% in the lowest; Figure 5b). Our explanation, which we have not tested, is that many essential proteins sit inside large complexes such as the ribosome, where the partners are already connected to each other and few paths need them. Bottlenecks tell us where processes meet, which is not where the cell is most fragile.

APP, ELAVL1 and NTRK1 also lead the degree ranking, so the bias described in analysis A affects them here too. And a shortest path is not a real pathway: it only says that a connection is possible.

## Analysis C. Louvain community detection

*Question: do the communities match known complexes and pathways?*

**Explanation.** Louvain [5] looks for groups with many edges inside and few between them. Modularity measures this by comparing the edges inside the groups with those expected from the degrees: $Q = \sum_c \left[\frac{L_c}{m} - \left(\frac{d_c}{2m}\right)^2\right]$, where $L_c$ is the number of edges inside community $c$ and $d_c$ the sum of its degrees.

**Objective and computational characteristics.** Louvain is a greedy heuristic. Each vertex starts alone and moves to the neighbouring community that most increases $Q$. The communities then become vertices and the process repeats. One pass costs $\Theta(n+m)$ and few passes are needed. It does not guarantee the best partition, the result depends on the vertex order, and maximising $Q$ can hide small communities [6].

**Biological justification.** Proteins of a complex or pathway work together, so they should interact more with each other. If so, communities should recover known groups without using any biological information.

**Application.** We ran ten seeds and kept the one with the highest modularity ($Q = 0.388$, 16 communities, 11 of them with at least 10 proteins). We tested each for over-represented pathways and complexes (hypergeometric test, false discovery rate below 5%; Figure 6).

| Proteins | Most significant pathways | Example of a complex |
|---|---|---|
| 1,295 | mRNA splicing, rRNA processing | Large ribosomal subunit (44 of 44) |
| 2,465 | Ubiquitination and proteasome | 26S proteasome (33 of 33) |
| 3,076 | Respiratory electron transport | Respiratory complex I (44 of 44) |
| 2,642 | Histone acetylation | Core mediator (25 of 26) |
| 124 | Mitochondrial translation | 39S mitochondrial ribosomal subunit (50 of 51) |

**Graph interpretation.** Modularity is three times that of networks with the same degrees (0.12). It barely changes between seeds (0.378–0.388), but the groups do: the mean similarity of two runs is 0.52 (NMI; 1 means identical). Many partitions are almost equally good. With a resolution of 5, which favours smaller groups, we obtain 153 communities and a similarity of 0.70.

**Biological interpretation.** Yes, at the level of broad functions. All 11 communities are enriched in at least one pathway, and 10 in a complex. Of 1,252 known complexes, 34.3% lie entirely in one community, against 1.2% when proteins are assigned at random. Five communities have more than 2,400 proteins, so they mix several processes. We can say that the network separates, for example, RNA processing from respiration, but not assign a function to one protein from its community alone. The databases also use part of the literature behind the network, so the comparison is not fully independent.

## Analysis D. Link prediction

*Question: which interactions might be missing from the dataset?*

**Explanation.** We score pairs of proteins that are not adjacent. Jaccard is the share of common neighbours, $\frac{|N(u)\cap N(v)|}{|N(u)\cup N(v)|}$. Adamic-Adar also counts them, but gives less weight to common neighbours that are hubs: $\sum_{w \in N(u)\cap N(v)} \frac{1}{\log \deg(w)}$. We add L3, which counts paths of length 3 and was proposed for protein networks [7], and a baseline that only multiplies the two degrees.

**Objective and computational characteristics.** The aim is to rank the 136 million non-adjacent pairs. One pair costs $\Theta(\deg(u)+\deg(v))$. Finding all common neighbours costs $\Theta(\sum_w \deg(w)^2)$, so hubs dominate the time. We used sparse matrices and checked that they give the same scores as NetworkX.

**Biological justification.** Not all pairs have been tested, so absent edges are partly unknown. Members of one complex share partners, and a pair with many common partners is a good candidate for an experiment.

**Application.** We tested the methods in two ways (Figure 8). First, we hid 10% of the edges and tried to recover them. Second, we checked whether the predictions from the complete network now appear in BioGRID.

| Method | AUC against random pairs | AUC against pairs of similar degree |
|---|---|---|
| Jaccard | 0.86 | 0.72 |
| Adamic-Adar | 0.88 | 0.70 |
| L3 | 0.94 | 0.67 |
| Degree only | 0.91 | 0.52 |

**Graph interpretation.** The usual test is misleading. Against random pairs, degree alone gets 0.91, because real edges involve hubs. Against pairs of similar degree it falls to chance, and the neighbour-based methods keep 0.67–0.72. That is their real contribution.

The best raw predictions are not useful either. Adamic-Adar proposes pairs of hubs such as NXF1–MOV10. A likely reason is that both were used as baits in large screens and share many partners without binding each other. Jaccard proposes proteins with a single, shared partner. After seeing this, we kept proteins with degree 10–149 (no hubs). Then 21 of the 100 best Adamic-Adar predictions are now in BioGRID, against 1.4% for pairs of similar degree.

**Biological interpretation.** Among the 500 best of these predictions, 26.2% join proteins of the same known complex, against 0.01% for pairs of similar degree. The clearest case is respiratory complex III (Figure 7). Our network has 25 interactions among ten of its subunits. The method proposes 16 more, and 9 of them are now in BioGRID. Six of the other seven involve UQCR11, so these are the first we would test. Being in the same complex does not prove direct contact, and an absent pair may have been tested without success.

# References

1. Hart T, et al. Evaluation and design of genome-wide CRISPR/SpCas9 knockout screens. *G3* (2017). doi:10.1534/g3.117.041277
2. Jeong H, et al. Lethality and centrality in protein networks. *Nature* 411:41–42 (2001).
3. Emdal KB, et al. Temporal proteomics of NGF-TrkA signaling identifies an inhibitory role for the E3 ligase Cbl-b in neuroblastoma cell differentiation. *Science Signaling* (2015). PubMed 25921289; interaction count from its BioGRID page.
4. Schaefer MH, Serrano L, Andrade-Navarro MA. Correcting for the study bias associated with protein–protein interaction measurements... *Frontiers in Genetics* 6:260 (2015).
5. Blondel VD, et al. Fast unfolding of communities in large networks. *J. Stat. Mech.* P10008 (2008).
6. Fortunato S, Barthélemy M. Resolution limit in community detection. arXiv:physics/0607100 (2007).
7. Kovács IA, et al. Network-based prediction of protein interactions. *Nature Communications* 10:1240 (2019).
8. Yu H, et al. The importance of bottlenecks in protein networks: correlation with gene essentiality and expression dynamics. *PLoS Comput. Biol.* 3(4):e59 (2007).
9. Brandes U, Pich C. Centrality estimation in large networks. *Int. J. Bifurcation and Chaos* 17(7):2303–2318 (2007).
