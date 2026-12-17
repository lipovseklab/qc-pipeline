# Choosing the number of programmes (k)

The programmes stage finds gene expression programmes (GEPs: sets of genes that are used together) with [cNMF](https://doi.org/10.7554/eLife.43803)
(consensus non-negative matrix factorisation). [cNMF](https://doi.org/10.7554/eLife.43803) needs k, the number of programmes. The stage chooses k with a
rule, so you do not choose it by eye.

## Tools used

This method would not be possible without the packages and methods below. Please cite them when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [cNMF](https://doi.org/10.7554/eLife.43803) ([GitHub](https://github.com/dylkot/cNMF)) | runs the factorisations and builds the consensus | 1.7.1 | MIT |

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.

## The rule in one line

**Increase k step by step. Stop at the first step that does not add a new, reliable programme.**

## The k grid

The stage runs [cNMF](https://doi.org/10.7554/eLife.43803) at several values of k, the k grid.

- Default: 6 values (`programmes_k_steps`) in steps of 10 (`programmes_k_step`). The grid starts at the number of
  clusters, rounded up to the step.
- Example: 17 clusters give 20, 30, 40, 50, 60, 70.
- Set `programmes_k` to use your own values.

For each k, [cNMF](https://doi.org/10.7554/eLife.43803) factorises the data 100 times (`programmes_n_iters`), each time from a different random start.

## Reliable and new programmes

Two different cut-offs are used here. Both can be 0.9, but they measure different things:

- **Cosine similarity** (0.9) decides whether two programmes are the same. It compares their gene weights: 1 = the
  same, 0 = nothing in common.
- **Reproducibility** (default 0.9) is the share of the runs that find a programme.

| Term | Meaning | Setting |
|---|---|---|
| reproducibility | the share of the runs that find the programme ¹ (a match: cosine of at least `programmes_k_rule_cosine`, 0.9) | – |
| reliable | reproducibility of at least r: the largest value (default 0.9). The others (default 0.8) are for information. | `programmes_k_rule_reproducibility` (0.8, 0.9) ³ |
| new | a reliable programme with no match at the previous k of the grid ² | – |

1. A run finds the programme when one of its components has a cosine similarity of 0.9 or more to it.
2. No programme at the previous k has a cosine similarity of 0.9 or more to it. A k with too few components for a
   consensus is left out of the rule, so "previous" is the previous usable k.
3. The largest value gives k. The report also shows the k rule at the other values, for information.

Why the largest r (default 0.9):

- A programme that is reliable at a larger r is also reliable at a smaller r. So the rule at the largest r always
  stops first.
- Its k is the same as the smallest pick over all r. The picks at the other r (default 0.8) show how much the
  cut-off matters.

## The steps

1. For each k, build the consensus programmes (after cNMF thresholding, below).
2. Count the new reliable programmes at each step of the grid, at each r.
3. Pick the k before the first step that adds none at the largest r (default 0.9).
4. If no step stops the rule, the stage uses the last usable k.

**Usable k.** A k is usable when at least k run components lie below its threshold.

- The per-k threshold always keeps enough.
- With `programmes_threshold` set, a k may not. The stage lists it as skipped and never chooses it.
- With one usable k (for example one value in `programmes_k`), the stage uses it without the rule.
- With no usable k, the stage stops.

**The rule depends on the step of the grid.** With a smaller step, each step adds fewer programmes, so the rule can
stop at a smaller k. Report the step together with k.

## cNMF thresholding

Before it builds the consensus, [cNMF](https://doi.org/10.7554/eLife.43803) removes the run components that are far from all the others. The local density
threshold sets which ones.

- The stage sets the threshold for each k from that k's histogram of local densities. It cuts in the first gap above
  the main group: the middle of the first run of 2 or more empty bins (60 bins, as the report draws them).
- If there is no gap, or the cut would remove half of the components or more, or keep fewer than k, there is no
  clear outlier group. The stage then keeps every component.
- The rule is permissive on purpose. A cut in the tail keeps a few outliers. A cut in the main group drops real
  components.
- `programmes_threshold` sets one threshold for every k instead. A k where it keeps fewer than k components is
  left out of the k rule.

The rule judges each k at its own threshold. So it judges the same programmes that the stage keeps.

## Choose k yourself

`programmes_selected_k` sets k for the scopes it names, by name: `all` for the whole data, else the subset's name.

```yaml
programmes_selected_k: {all: 40, neurons: 20}
```

- Each k must be in that scope's grid. If not, the run stops after that scope's prepare step, before its
  factorisations. Other scopes may already have started theirs.
- Each k must also be usable. A k in the grid with too few components for a consensus (for example with a fixed
  `programmes_threshold`) stops the run at that scope's consensus step, after its factorisations.
- A name that is not a scope stops the run at launch.
- A scope that you do not name uses the rule.
- Run again with `-resume`: the stage reuses the factorisations, and only the consensus and later steps run again.

The report tab **Programmes › Choosing k** shows the new reliable programmes at each step, the density histograms
and the threshold for each k.

## References

Every package and method on this page, with versions and licences: [Citations](../citations.md).

- cNMF: Kotliar D, Veres A, Nagy MA, et al. *eLife* 8:e43803 (2019).
  [doi:10.7554/eLife.43803](https://doi.org/10.7554/eLife.43803). Version 1.7.1
