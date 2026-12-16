# Estimating dispersion

The dispersion of each gene is estimated using groups of similar nuclei: the dispersion groups. The clusters stage
needs this estimate before it splits the counts.

Where the groups come from:

- By default, the stage makes them with Leiden on the scope's graph, at a low resolution (0.4). See
  [Default groups](#default-groups).
- Or you give an obs column, for example coarse cell-type labels. See [Custom groups](#custom-groups).

The dispersion groups are clusters, but they are distinct from the stage's output clusters, as they have not been
validated by count splitting. They exist before the split, and have one job: to set what counts as noise. The stage
never tests, merges or selects them, and does not report them as results.

## Role in the count split

The stage uses the negative binomial version of [count splitting](count-split.md). To split a gene's counts into two
independent halves, it needs the gene's [theta](https://doi.org/10.1186/s13059-019-1874-1), the size parameter of
the negative binomial. Theta measures how much the counts vary beyond a Poisson model: the lower theta, the more they
vary. A gene with no extra variation gets an infinite theta, and is split as Poisson.

The stage estimates theta around an expected count for each nucleus:

- Expected count = the rate of the gene in the nucleus's dispersion group and replicate × the nucleus's size factor.
- Theta comes from how far the real counts are from these expected counts, by the
  [method of moments](https://doi.org/10.1093/biostatistics/kxm030).
- Theta is one value per gene, over all nuclei of the scope.

So the groups decide what counts as noise. A difference between groups is signal. A difference inside a group is
noise.

## Group resolution

| Groups | Theta | The halves | The clusters |
|---|---|---|---|
| Too coarse ¹ | too low ² | negatively correlated: real differences shrink in half B | too many merges, which can merge real clusters |
| Too fine | a little too high ³ | share some signal | not enough merges: some clusters that are not real stay |
| Near the cell-type level | about right | close to independent | both errors are small |

1. For example, the replicate only.
2. Differences between cell types count as noise, so the counts look more variable than they are.
3. Part of a real difference goes into the group rates, so the counts look less variable than they are.

A grouping a little too coarse leans towards merging, which is the safer side. Only a grouping far too coarse, such as
the replicate alone, makes the merge rule merge real clusters.

### Checking the groups

The stage checks each dispersion group in every split. When a group is too coarse, the two halves of a gene are
negatively correlated within the clusters of half A.

1. For each gene, the stage correlates its counts in half A with its counts in half B, within the group. It first
   removes each cluster's mean (per replicate), so only the variation within clusters is compared. It uses only
   clusters with at least 20 nuclei in a replicate, and genes found in at least 10% of these nuclei. A group with
   fewer than 20 such nuclei, or with no such gene, is not checked.
2. A gene counts as negative when this correlation is more than 3 standard deviations below 0, for a group of that
   size. By chance, about 0.1% of genes do this.
3. A split flags the group when more than 5% of its genes are negative.
4. The report names a group as too coarse when at least half of the splits flag it.

The check is a flag that does not stop the run. If the report names a group, give finer groups with
`clusters_dispersion_groups` (see [Custom groups](#custom-groups)).

The Methods tab also gives the share of genes with infinite theta (Poisson-like) and the median theta of the other
genes.

## Default groups

For each scope, the stage makes Leiden clusters on the scope's own graph at resolution
`clusters_dispersion_resolution` (default 0.4).

- 0.4 is lower than the clusters' start resolutions (0.6 to 1.0), so the groups are coarser than the clusters: about
  the level of the main cell types.
- In testing, groups at 0.4 split the counts as well as coarse cell-type labels did. A lower resolution came closer
  to "too coarse", and a higher one to "too fine".

- Leiden uses the run's seed and the QC stage's Leiden setting (`qc_leiden`), as the splits do.
- The groups go into obs `dispersion_group` (whole data) or `dispersion_group_<subset>` (a subset).
- The expected counts come from each dispersion group × replicate. Without a replicate column, they come from the
  group alone.

The QC stage's clusters (`cluster_qc`) are not used. The QC stage makes them on every nucleus before the outlier
filter, and for a subset, on the whole data.

## Custom groups

To use your own groups, set `clusters_dispersion_groups` to an obs column. Leiden does not run then.

- Coarse cell-type labels are the best groups, when you have them: for example the main cell classes from an earlier
  annotation. Label every nucleus that passes QC.
- Without trusted labels, the default is a good choice.

- The column must have no missing values in the scope. The clusters stage checks this before the long TopOMetry fit
  and stops with the number of missing values.
- The launch check only checks that the column is there. Nuclei outside every scope may have blanks.

**Do not name your replicate column `dispersion_group` or `dispersion_group_<subset>`.** The stage writes these
columns, so the run stops at launch and asks you to rename the replicate column.

## Outputs

| Where | What it holds |
|---|---|
| obs `dispersion_group[_<subset>]` | the group of each nucleus, in the clusters AnnData |
| `uns['<record>']['dispersion']` | the source, the number of groups, and the nuclei per group ¹ |
| `uns['<record>']['split check']` | the split check ² |
| clusters report, Methods tab | the groups in one line, and the split check |

1. The source is Leiden and its resolution, or your column. With replicates, the record also gives the smallest
   group × replicate.
2. The share of Poisson-like genes, the median theta, and the groups that look too coarse. See
   [Checking the groups](#checking-the-groups).

A small group has little weight, because theta is one value per gene over all nuclei.

## Options

You can change these options to suit your data.

| Setting | Default | What it does |
|---|---|---|
| `clusters_dispersion_resolution` | 0.4 | Leiden resolution of the dispersion groups, on the scope's graph |
| `clusters_dispersion_groups` | none | an obs column to use as the groups instead of Leiden |

## References

Every package and method on this page, with versions and licences: [Citations](../citations.md).

- Count splitting: Neufeld A, Gao LL, Popp J, Battle A, Witten D. *Biostatistics* 25:270–287 (2024).
  [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047)
- Negative binomial count splitting: Neufeld A, et al. arXiv:2307.12985 (2023).
  [doi:10.48550/arXiv.2307.12985](https://doi.org/10.48550/arXiv.2307.12985)
- Negative binomial dispersion and its estimators, including the method of moments: Robinson MD, Smyth GK.
  *Biostatistics* 9:321–332 (2008). [doi:10.1093/biostatistics/kxm030](https://doi.org/10.1093/biostatistics/kxm030)
- Theta in single-cell counts: Hafemeister C, Satija R. *Genome Biol* 20:296 (2019).
  [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1)
- Leiden: Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z). leidenalg 0.10.2
