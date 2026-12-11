---
title: "Hubs, bottlenecks, modules and missing links in the human protein interactome"
subtitle: "Group Research Project, Algorithms and Data Structures"
author: "Òscar Miguel, Ivan Rodriguez Moliner, Pepe Merino, Yeray de Manuel Álvarez"
date: "December 2026"
geometry: margin=2.3cm
fontsize: 11pt
colorlinks: true
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

# Introduction and biological background

Most proteins work by binding other proteins. The complete set of these contacts is the interactome. We ask how the human interactome is organised: which proteins are central, which ones connect different processes, which ones work in groups, and which contacts may still be missing.

This matters in health and disease, because altering one protein can affect those around it. The interactome is too large to study by eye, so we model it as a graph. Task 1 of the project covers this section and the next two, and the figures required by Task 5 appear next to the results they support.

# Description of the dataset

We use the human protein-protein interaction network of Agrawal, Zitnik and Leskovec [1], distributed by SNAP as PP-Pathways. It gathers physical interactions from 15 databases, supported by experiments.

**Cleaning.** The file matches the figures published by SNAP (21,557 vertices and 342,353 edges). When we looked up the IDs at NCBI, however, 4,085 vertices (18.9%) belonged to other species, mainly mouse, yeast and rat, and to viruses such as HIV-1. No edge joins two of them, so their neighbourhoods are incomplete by construction. We kept the human proteins, merged 98 IDs that NCBI had replaced, and removed 809 vertices that NCBI does not classify as protein genes (RNA genes, pseudogenes, withdrawn and unknown entries). We also removed self-loops and the 67 vertices left without edges. The result has **16,508 proteins and 310,040 interactions**.

# Graph representation of the network

We represent it as a graph $G = (V, E)$.

| Element | In our network |
|---|---|
| Vertices $V$ | Proteins, each identified by the NCBI Entrez ID of its gene |
| Edges $E$ | Physical interactions reported by experiments |
| Direction | Undirected: if A binds B, then B binds A |
| Weights | Unweighted: an interaction is either reported or not |

Using genes as vertices means that all the variants of a protein made from one gene are the same vertex. An unweighted edge also says nothing about how strong a contact is, or in which tissue it happens.

**Meaning of the edges.** An edge can be a stable contact inside a complex, a short contact in which one protein modifies another, or a signalling contact. Joining two proteins does not tell us that one activates or blocks the other.

# Global network analysis (Task 2)

| Property | Value |
|---|---|
| Vertices $n$, edges $m$ | 16,508, 310,040 |
| Density $D = 2m/(n(n-1))$ | 0.0023 |
| Degree: mean, median, maximum | 37.6, 15, 2,083 (APP) |
| Connected components | 6; the largest has 16,495 vertices (99.9%) |
| Average distance | 3.07 $\pm 0.02$ (estimated) |
| Diameter | between 8 and 10 (bounds) |
| Average clustering, transitivity | 0.137, 0.126 |
| Degree assortativity | $-0.050$ |
| Modularity (Louvain) | 0.378--0.388 over ten seeds |

Distances, clustering, assortativity and modularity refer to the largest component.

To know which values are noteworthy, we built five random networks in which every protein keeps its degree but its partners are shuffled (Figure 1). A value that changes after shuffling depends on *who* interacts with whom, not only on *how many* partners each protein has.

![The interactome compared with the mean of five random networks in which every protein keeps its degree.](../figures/fig3_real_vs_random.pdf){width=88%}


**Density.** Only 0.23% of the possible edges exist, so the graph is sparse. Each protein binds a small, specific set of partners. Part of the sparsity is also missing data, because not every pair has been tested.

**Degree distribution** (Figure 2). Half of the proteins have 15 partners or fewer, while the top 1% hold 13.6% of all edge ends. In a random network with the same mean, a protein with more than 100 partners would be practically impossible. The distribution is heavy-tailed. We do not call it scale-free: that needs a formal test, and Broido and Clauset found that few real networks pass it [2]. Degree is also affected by how often each protein has been studied [3].

![Degree distribution of the human interactome (logarithmic axes). The dashed line is a random network with the same mean degree.](../figures/fig1_degree_distribution.pdf){width=68%}


**Connected components.** Nearly all proteins are connected. The five small components are specialised groups: the sweet and umami taste receptors (TAS1R1--3), urotensins and their receptor (UTS2, UTS2B, UTS2R), the SCUBE proteins, ARTN with its receptor GFRA3, and CLEC2A with KLRF2. They are probably isolated because few of their interactions have been recorded, not because they act alone.

**Distance and diameter** (Figure 3). Any two proteins are about three steps apart on average, and 98.5% of pairs are within four. The shuffled networks give a similar value (2.95), so the degrees alone, hubs included, explain the short distances. This suggests that a perturbation can reach most of the network in a few steps. It is only a possibility: a path in the graph is not necessarily a signal in the cell, since its proteins may never be present together.

*Why sampling is valid.* Exact distances need a BFS from each of the 16,495 vertices, with total cost $\Theta(n(n+m))$. We ran BFS from 1,000 random vertices. Each one gives its exact distance to all the others, so their mean is an unbiased estimate, and the 95% margin is only $\pm 0.02$. For the diameter, the longest distance found is a lower bound (8). Twice the smallest eccentricity found is an upper bound (10), because any two vertices can be joined through that central vertex.

![Distances between pairs of proteins, from 1,000 sampled starting vertices.](../figures/fig2_distances.pdf){width=62%}


**Clustering.** The average clustering is 0.137, three times the shuffled value (0.047). Two partners of a protein tend to bind each other, as expected for proteins that work in complexes. Some experiments add to this, because they report all proteins of a purified complex as interacting.

**Assortativity.** It is slightly negative ($-0.050$): hubs tend to bind proteins with few partners. The shuffled networks give almost the same value ($-0.056$), so it follows from the degrees and we do not give it a biological meaning.

**Community structure.** Modularity is 0.38, against 0.12 in the shuffled networks. The interactome is divided into groups that interact more among themselves. Analysis C tests whether these groups match known complexes and pathways.

**Summary.** Sparsity and short distances follow mainly from the degrees. Clustering and communities do not, so they are where the biological organisation shows.

# Individual analyses (Task 3)

All four analyses use the largest component (16,495 proteins, 310,032 interactions). Three external sources help to interpret them: the 684 core-essential genes CEG2, which human cell lines need in CRISPR screens [4] (678 are in our network); Reactome pathways and EBI Complex Portal complexes; and BioGRID release 5.0.264, to see which interactions have been reported since.

## Analysis A. Degree and eigenvector centrality

**Author:** Òscar Miguel

*Question: which proteins are the hubs of the human interactome?*

**Explanation.** Degree centrality is the fraction of the other vertices adjacent to $v$: $C_D(v) = \deg(v)/(n-1)$. Eigenvector centrality also looks at who the neighbours are: $x_v = \frac{1}{\lambda}\sum_{u \in N(v)} x_u$, so a protein scores high if its partners score high.

**Objective and computational characteristics.** Degree measures local connectivity and costs $\Theta(n+m)$. Eigenvector centrality measures how close a protein is to the dense core of the network. It is computed by power iteration: each vertex repeatedly takes the sum of its neighbours' scores, at $\Theta(n+m)$ per iteration, until the scores stop changing.

**Biological justification.** In yeast, deleting a highly connected protein is more likely to be lethal [5]. We test whether human hubs are also enriched in essential genes.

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

The top of the ranking needs care. Most NTRK1 interactions appear in a single paper, and one mass-spectrometry study of this receptor contributes 1,928 interactions to BioGRID [6]. Degree also grows with how often a protein is tested [3]. If we count only interactions reported in two or more papers, CUL3 and TP53 come first. We consider these two the best-supported hubs. Being a hub does not make a protein essential: neither APP, NTRK1, CUL3 nor TP53 is in the core-essential set.

![(a) Degree and eigenvector centrality of each protein, with core-essential genes in orange. (b) Core-essential genes by degree decile.](../figures/fig4_hubs.pdf){width=100%}


## Analysis B. Betweenness centrality

**Author:** Ivan Rodriguez Moliner

*Question: which proteins are bottlenecks between pathways?*

**Explanation.** Betweenness is the share of shortest paths that pass through a vertex: $C_B(v) = \sum_{s \neq v \neq t} \frac{\sigma_{st}(v)}{\sigma_{st}}$, where $\sigma_{st}$ is the number of shortest paths between $s$ and $t$, and $\sigma_{st}(v)$ those that go through $v$. We report it normalised, between 0 and 1.

**Objective and computational characteristics.** It finds the vertices that connect distant parts of the network. Brandes' algorithm runs a BFS from each vertex, and then goes back along the shortest paths adding up each vertex's share. The total cost is $\Theta(n \cdot m)$ in our connected graph, so we used only a random sample of starting vertices, an established approximation [11].

*Why sampling is valid.* Each starting vertex contributes one term of the sum, so a random sample estimates the total. We ran four independent batches of 2,000 vertices and averaged them. Two batches share 43--47 of their top 50 proteins, and their complete rankings have a Spearman correlation of 0.97. The estimates of proteins with few partners are less precise, so we do not interpret them one by one.

**Biological justification.** A protein that lies on many shortest paths may link different processes. In yeast, bottlenecks tend to be essential [10], and we test it in human.

**Application.** Following the idea in [10], we called hubs the top 20% by degree and bottlenecks the top 20% by betweenness (Figure 5). The highest values are APP (0.087), ELAVL1 (0.065), NTRK1 (0.040), XPO1 (0.022) and GRB2 (0.021).

| Class | Proteins | Median degree | Core-essential |
|---|---|---|---|
| Hub and bottleneck | 2,521 | 104 | 12.9% |
| Hub, not bottleneck | 778 | 64 | 13.0% |
| Bottleneck, not hub | 778 | 33 | 1.7% |
| Neither | 12,418 | 9 | 1.9% |

**Graph interpretation.** The top 1% of proteins hold 42% of all betweenness, so shortest paths are concentrated in few vertices. Betweenness follows degree closely (Spearman 0.91), so most bottlenecks are hubs. Part of the value of the first ones comes from proteins with a single partner: APP is the only connection of 74 proteins.

**Biological interpretation.** XPO1 and NXF1, two of the main bottlenecks, are core-essential, and their interactions are spread over several communities. But being a bottleneck does not by itself point to essential genes. Non-hub bottlenecks are no more essential than ordinary proteins (1.7% and 1.9%). Among hubs of similar degree, those that are *not* bottlenecks are more often essential in all five groups (for example, 10% against 4% in the lowest; Figure 5b). The reason is mostly where these proteins sit. Hubs that are not bottlenecks are more often in complexes of ten or more proteins (32% against 16%), and their partners are more connected to each other (median clustering 0.18 against 0.09), so few paths need them. Outside such complexes the difference almost disappears (9.4% against 7.8%), and inside them hub-bottlenecks are the more essential (41% against 21%). Complex membership matters more than being a bottleneck.

![(a) Betweenness grows with degree. (b) Core-essential genes among hubs of similar degree, by whether they are also bottlenecks.](../figures/fig5_bottlenecks.pdf){width=100%}


APP, ELAVL1 and NTRK1 also lead the degree ranking, so the bias described in analysis A affects them here too. And a shortest path is not a real pathway: it only says that a connection is possible.

## Analysis C. Louvain community detection

**Author:** Yeray de Manuel Álvarez

*Question: do the communities match known complexes and pathways?*

**Explanation.** Louvain [7] looks for groups with many edges inside and few between them. Modularity measures this by comparing the edges inside the groups with those expected from the degrees: $Q = \sum_c \left[\frac{L_c}{m} - \left(\frac{d_c}{2m}\right)^2\right]$, where $L_c$ is the number of edges inside community $c$ and $d_c$ the sum of its degrees.

**Objective and computational characteristics.** Louvain is a greedy heuristic. Each vertex starts alone and moves to the neighbouring community that most increases $Q$. The communities then become vertices and the process repeats. One pass costs $\Theta(n+m)$ and few passes are needed. It does not guarantee the best partition, the result depends on the vertex order, and maximising $Q$ can hide small communities [8].

**Biological justification.** Proteins of a complex or pathway work together, so they should interact more with each other. If so, communities should recover known groups without using any biological information.

**Application.** We ran ten seeds and kept the one with the highest modularity ($Q = 0.388$, 16 communities, 11 of them with at least 10 proteins). We tested each for over-represented pathways and complexes (hypergeometric test, false discovery rate below 5%; Figure 6).

| Proteins | Most significant pathways | Example of a complex |
|---|---|---|
| 1,295 | mRNA splicing, rRNA processing | Large ribosomal subunit (44 of 44) |
| 2,465 | Ubiquitination and proteasome | 26S proteasome (33 of 33) |
| 3,076 | Respiratory electron transport | Respiratory complex I (44 of 44) |
| 2,642 | Histone acetylation | Core mediator (25 of 26) |
| 124 | Mitochondrial translation | 39S mitochondrial ribosomal subunit (50 of 51) |

**Graph interpretation.** Modularity is three times that of networks with the same degrees (0.12). It barely changes between seeds (0.378--0.388), but the groups do: the mean similarity of two runs is 0.52 (NMI; 1 means identical). Many partitions are almost equally good. With a resolution of 5, which favours smaller groups, we obtain 153 communities and a similarity of 0.70.

![The eight communities with at least 100 proteins. Labels show the most significant Reactome pathway and the three proteins with highest degree. Wider lines mean more interactions relative to the sizes of both communities.](../figures/fig6_communities.pdf){width=100%}


**Biological interpretation.** Yes, at the level of broad functions. All 11 communities are enriched in at least one pathway, and 10 in a complex. Of 1,252 known complexes, 34.3% lie entirely in one community, against 1.2% when proteins are assigned at random. Five communities have more than 2,400 proteins, so they mix several processes. We can say that the network separates, for example, RNA processing from respiration, but not assign a function to one protein from its community alone. The databases also use part of the literature behind the network, so the comparison is not fully independent.

## Analysis D. Link prediction

**Author:** Pepe Merino

*Question: which interactions might be missing from the dataset?*

**Explanation.** We score pairs of proteins that are not adjacent. Jaccard is the share of common neighbours, $\frac{|N(u)\cap N(v)|}{|N(u)\cup N(v)|}$. Adamic-Adar also counts them, but gives less weight to common neighbours that are hubs: $\sum_{w \in N(u)\cap N(v)} \frac{1}{\log \deg(w)}$. We add L3, which counts paths of length 3 and was proposed for protein networks [9], and a baseline that only multiplies the two degrees.

**Objective and computational characteristics.** The aim is to rank the 136 million non-adjacent pairs. One pair costs $\Theta(\deg(u)+\deg(v))$. Finding all common neighbours costs $\Theta(\sum_w \deg(w)^2)$, so hubs dominate the time. We used sparse matrices and checked that they give the same scores as NetworkX.

**Biological justification.** Not all pairs have been tested, so absent edges are partly unknown. Members of one complex share partners, and a pair with many common partners is a good candidate for an experiment.

**Application.** We tested the methods in two ways (Figure 7). First, we hid 10% of the edges and tried to recover them. Second, we checked whether the predictions from the complete network now appear in BioGRID.

| Method | AUC against random pairs | AUC against pairs of similar degree |
|---|---|---|
| Jaccard | 0.86 | 0.72 |
| Adamic-Adar | 0.88 | 0.70 |
| L3 | 0.94 | 0.67 |
| Degree only | 0.91 | 0.52 |

**Graph interpretation.** The usual test is misleading. Against random pairs, degree alone gets 0.91, because real edges involve hubs. Against pairs of similar degree it falls to chance, and the neighbour-based methods keep 0.67--0.72. That is their real contribution.

![(a) AUC when recovering hidden interactions. (b) Share of the best predictions now reported in BioGRID, without hubs.](../figures/fig8_link_prediction.pdf){width=100%}


The best raw predictions are not useful either. Adamic-Adar proposes pairs of hubs such as NXF1--MOV10. A likely reason is that both were used as baits in large screens and share many partners without binding each other. Jaccard proposes proteins with a single, shared partner. After seeing this, we kept proteins with degree 10--149 (no hubs). Then 21 of the 100 best Adamic-Adar predictions are now in BioGRID, against 1.4% for pairs of similar degree.

**Biological interpretation.** Among the 500 best of these predictions, 26.2% join proteins of the same known complex, against 0.01% for pairs of similar degree. The clearest case is respiratory complex III (Figure 8). Our network has 25 interactions among ten of its subunits. The method proposes 16 more, and 9 of them are now in BioGRID. Six of the other seven involve UQCR11, so these are the first we would test. Being in the same complex does not prove direct contact, and an absent pair may have been tested without success.

![Respiratory complex III: interactions in our network and those predicted by Adamic-Adar.](../figures/fig7_complex_iii.pdf){width=62%}

# Biological insights and discussion (Task 4)

**Essential genes are in the core, not on the bridges.** The three centralities choose different proteins: only 39 of the 165 in each top 1% are in all three lists. Their relation with essential genes differs too. Among the top 1%, 46% are core-essential by eigenvector, 25% by degree and 10% by betweenness; the average is 4%. Having many partners matters less than having partners in the dense core.

**One community holds a large part of the essential genes.** The community of mRNA splicing and the ribosome (analysis C) has 8% of the proteins but 37% of the core-essential genes. Essential genes are also more often in complexes of ten or more proteins than the rest (40% against 5%). Together with the result above, this suggests that cell lines depend above all on their large molecular machines. The CEG2 genes come from cells grown in the laboratory, so genes needed only by a whole organism are not among them.

**Hubs can be real or produced by the data.** CUL3, TP53, UBC and ESR1 are in all three lists and have the most interactions reported in two or more papers among those that are (Figure 9). APP, NTRK1 and ELAVL1 lead by degree, but over 80% of their interactions are not in two or more papers. The same bias probably explains why link prediction first proposed pairs of hubs. An algorithm ranks the data, including the way they were collected.

**The same module appears by two methods.** Louvain recovers protein complexes without knowing them, and link prediction completes them: 9 of the 16 interactions it proposes in respiratory complex III are now in BioGRID. Both use the same property, the high clustering that distinguishes the interactome from random networks (Figure 1).

![The 40 proteins with most interactions reported in two or more papers. Larger circles mean more of these interactions.](../figures/fig9_hub_network.pdf){width=82%}

**Limitations.** The network joins interactions from many tissues and conditions, which may never happen together. It mixes direct contacts with proteins purified together, and absent edges are partly untested pairs. Our comparisons show associations, not causes.

# Conclusions

1. The human interactome is sparse and almost fully connected, with short distances. Its degrees explain the distances, but not its clustering and communities, which reflect biological organisation.
2. Hubs are enriched in essential genes, and proteins close to the dense core even more. Bottlenecks mark where processes meet, but do not by themselves point to essential genes.
3. Louvain communities match broad functions and known complexes. The exact groups change between runs.
4. Shared partners help to predict missing interactions once hubs are set aside.
5. The way the data were collected affects every result, so checking against independent sources was as important as the algorithms.

# Contribution of each group member

All four members studied the original article, worked out together how to represent the network (Task 1), combined the results of the four analyses (Task 4) and made the figures (Task 5).

| Member | Individual analysis | Joint work |
|--------|--------|------------------------|
| Òscar Miguel | A. Degree and eigenvector centrality | Degree distribution and density (Task 2); limitations and conclusions; checked that the results are reproducible; wrote the introduction and the description of the dataset |
| Ivan Rodriguez Moliner | B. Betweenness centrality | Chose the dataset; distances and diameter (Task 2); discussion of biological insights; organised and documented the code; set up the GitHub repository; wrote the graph representation and global network analysis |
| Yeray de Manuel Álvarez | C. Louvain community detection | Clustering and community structure (Task 2); limitations and conclusions; organised and documented the code; wrote the biological insights and conclusions |
| Pepe Merino | D. Link prediction | Connected components and comparison with random networks (Task 2); discussion of biological insights; organised and documented the code; checked that the results are reproducible; assembled and revised the final report |

# Data and code

The README file explains how to reproduce the results. Every random step uses a fixed seed. Sources, consulted on 8 December 2026: SNAP BioData, NCBI Gene, Reactome, EBI Complex Portal, UniProt and BioGRID 5.0.264. Analyses use NetworkX 3.7 [12].

# References

1. Agrawal M, Zitnik M, Leskovec J. Large-scale analysis of disease pathways in the human interactome. *Pacific Symposium on Biocomputing* 23:111--122 (2018).
2. Broido AD, Clauset A. Scale-free networks are rare. *Nature Communications* 10:1017 (2019).
3. Schaefer MH, Serrano L, Andrade-Navarro MA. Correcting for the study bias associated with protein--protein interaction measurements reveals differences between protein degree distributions from different cancer types. *Frontiers in Genetics* 6:260 (2015).
4. Hart T, et al. Evaluation and design of genome-wide CRISPR/SpCas9 knockout screens. *G3* (2017). doi:10.1534/g3.117.041277
5. Jeong H, et al. Lethality and centrality in protein networks. *Nature* 411:41--42 (2001).
6. Emdal KB, et al. Temporal proteomics of NGF-TrkA signaling identifies an inhibitory role for the E3 ligase Cbl-b in neuroblastoma cell differentiation. *Science Signaling* (2015). PubMed 25921289. Interaction count from its BioGRID page.
7. Blondel VD, et al. Fast unfolding of communities in large networks. *Journal of Statistical Mechanics* P10008 (2008).
8. Fortunato S, Barthélemy M. Resolution limit in community detection. arXiv:physics/0607100 (2007).
9. Kovács IA, et al. Network-based prediction of protein interactions. *Nature Communications* 10:1240 (2019).
10. Yu H, et al. The importance of bottlenecks in protein networks: correlation with gene essentiality and expression dynamics. *PLoS Computational Biology* 3(4):e59 (2007).
11. Brandes U, Pich C. Centrality estimation in large networks. *International Journal of Bifurcation and Chaos* 17(7):2303--2318 (2007).
12. NetworkX documentation. https://networkx.org/documentation/stable/
