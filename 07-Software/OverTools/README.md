# OverTools

**Overlapping communities in psychological networks**

Psychological items (e.g., symptoms) are often associated with more than one
construct, but traditional community detection algorithms assign each item to
a single community. OverTools detects overlapping communities in psychological
networks:

- `WOS()` implements the **Walktrap-Guided Overlap Search**, which searches for
  the community assignment that maximises the Overlap-Reward Modularity from an
  initial Walktrap community assignment.
- `Qorm()` computes the **Overlap-Reward Modularity** (Q<sub>ORM</sub>), which
  extends the traditional modularity with a reward given when items strongly
  associated with one or more secondary communities are considered overlapping.
- `WalkOv()` implements the **Walktrap with overlapping symptoms** (Walk-Ov)
  algorithm, in which items are overlapping when their network loadings on
  secondary communities are above 0.20.
- `plotOverlap()` plots a network with overlapping communities, dividing the
  overlapping items into slices, one for each of their communities.

## Installation

```r
install.packages("OverTools")
```

## Example

Mood adjectives from the Motivational State Questionnaire (`psychTools::msq`):

```r
library(OverTools)

# Load data (mood adjectives)
items <- c("active", "alert", "aroused", "energetic", "wakeful", "vigorous",
           "sleepy", "tired", "drowsy", "idle", "anxious", "jittery",
           "nervous", "tense", "fearful", "calm", "relaxed", "at.ease",
           "quiet", "still", "happy", "content", "sad", "blue")
X <- psychTools::msq[, items]

# Estimate WOS
fit <- WOS(X)
fit
```

```
Model: EBICglasso

----

Algorithm: Walktrap-Guided Overlap Search (WOS)
Maximum communities per item: 3

Number of communities: 6
Overlapping nodes: 1

Community 1: active, alert, aroused, energetic, wakeful, vigorous
Community 2: sleepy, tired, drowsy
Community 3: idle, calm, quiet, still
Community 4: anxious, jittery, nervous, tense, fearful
Community 5: calm, relaxed, at.ease, happy, content
Community 6: sad, blue

  calm: communities 3, 5

----

Unidimensional: No

----

Qorm: 0.516
```

*Calm* overlaps between low arousal (idle, quiet, still) and positive affect
(relaxed, at ease, happy, content):

<img src="man/figures/README-msq-WOS.png" alt="Network of the mood adjectives coloured by the WOS community assignment, with calm divided between two communities" width="500">

## Citation

To cite the Overlap-Reward Modularity (Q<sub>ORM</sub>) or the Walktrap-Guided Overlap Search (WOS):

> Santiago, P. H. R., Sawyer, A., Quintero, A., & Jamieson, L. (2026).
> Development of the Walktrap-Guided Overlap Search for overlapping community
> detection in psychological networks: a Monte Carlo simulation study.
> *PsyArXiv*.

To cite the Walktrap with overlapping symptoms (Walk-Ov) algorithm:

> Santiago, P. H. R., Soares, G. H., Quintero, A., & Jamieson, L. (2024).
> Comparing the Clique Percolation algorithm to other overlapping community
> detection algorithms in psychological networks: A Monte Carlo simulation
> study. *Behavior Research Methods*, *56*(7), 7219–7240. https://doi.org/10.3758/s13428-024-02415-2

These are also available in R with `citation("OverTools")`.

## License

GPL (>= 3)
