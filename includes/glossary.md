<!-- Hover boxes: every word below gets a dotted underline and a tooltip on every page (abbr + content.tooltips).
Matches are exact and case-sensitive: add a line for each form used (singular, plural). Keep each meaning short
and plain. This file is appended to every page by pymdownx.snippets (zensical.toml). -->

*[AnnData]: The file format of the data: a matrix of counts (nuclei × genes) with tables about the nuclei (obs) and genes (var)
*[obs]: The AnnData table with one row per nucleus
*[var]: The AnnData table with one row per gene
*[obsm]: AnnData arrays with one row per nucleus, for example a 2-D map
*[uns]: The AnnData store for anything else, for example a stage's record of its settings
*[scope]: The whole data or one subset. Each scope runs on its own and writes its own folder
*[scopes]: The whole data and each subset. Each scope runs on its own and writes its own folder
*[contract]: The list of what a stage's input AnnData must hold. Checked before any task runs
*[MAD]: Median absolute deviation: a measure of spread around the median that few extreme values cannot move
*[MADs]: Median absolute deviations: a measure of spread around the median that few extreme values cannot move
*[log1p]: log(1 + x): a log scale that keeps 0 at 0
*[theta]: The negative binomial size of a gene. The lower theta, the more the counts vary beyond a Poisson model. Infinite theta = Poisson
*[dispersion groups]: Coarse clusters (Leiden, resolution 0.4, or your labels) that the count split uses to estimate each gene's theta. Not validated by count splitting, so distinct from the output clusters
*[pseudobulk]: The summed counts of one cluster in one replicate, used as one sample in a test
*[glmTreat]: An edgeR test that counts genes whose change is significantly larger than a set fold change
*[edgeR]: An R package for testing differences in counts between groups
*[DGE]: Differential gene expression: genes whose expression differs between two groups
*[DGEs]: Differential gene expression tests: genes whose expression differs between two groups
*[FDR]: False discovery rate: the expected share of false findings among the genes called
*[Leiden]: A method that finds groups (clusters) of densely linked nuclei in a graph
*[TopOMetry]: A tool that builds and scores representations of the data, and the graph that clusters are made from
*[medoid]: The most typical member of a group: the one most similar to all the others
*[ARI]: Adjusted Rand index: how alike two clusterings are. 1 = the same; 0 = no better than chance
*[Jaccard]: Shared nuclei divided by all nuclei of two clusters. 1 = the same nuclei
*[cNMF]: Consensus non-negative matrix factorisation: finds gene expression programmes from many runs
*[GEP]: Gene expression programme: a set of genes that are used together
*[GEPs]: Gene expression programmes: sets of genes that are used together
*[usage]: How much a nucleus uses a programme. The usages of one nucleus sum to 1
*[Otsu]: A method that finds the best cut between two groups in a histogram
*[ULM]: Univariate linear model (decoupler): fits each gene's value against membership of a gene set. The score is the t-value of the slope
*[HVGs]: Highly variable genes: the genes that vary most between nuclei
*[ambient RNA]: RNA free in the suspension, from cells and nuclei that broke during the preparation. A droplet or well captures it with a nucleus
*[doublet]: A droplet or well that held two nuclei, not one
*[doublets]: Droplets or wells that held two nuclei, not one
*[singlets]: Nuclei that the doublet callers did not call doublets
*[replicate]: An independent biological sample, for example one animal or one pool of animals
*[replicates]: Independent biological samples, for example animals or pools of animals
