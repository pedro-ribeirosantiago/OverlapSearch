# Walktrap-Guided Overlap Search

Overlapping community detection algorithms can identify symptoms that belong to more than one community in a psychological network. Existing approaches, such as Clique Percolation, rely on fuzzy modularity, which favours an overlapping assignment only when a symptom is almost equally associated with two communities. Psychological theory and research, however, suggest that overlapping symptoms are substantively, but not necessarily equally, associated with multiple psychopathologies.

To address this, we developed the **Overlap-Reward Modularity (Q<sub>ORM</sub>)**, a modularity extension for evaluating overlapping and non-overlapping community assignments, and the **Walktrap-Guided Overlap Search (WOS)**, an algorithm for detecting overlapping communities.

- [Study 1](03-Simulation-Study-1/) (simulation) tested whether Q<sub>ORM</sub> favours the true community assignment.
- [Study 2](04-Simulation-Study-2/) (simulation) compared WOS with the Walk-OV algorithm and the top 20% bridge strength centrality.
- [Study 3](05-Empirical-Study-3/) compared Walktrap, Walk-Ov and WOS on personality and mental health networks.

## Instructions to reproduce Study 3 findings

Create `Study3-Local/Data/` in the repository root. If you already keep the files elsewhere, set `STUDY3_DIR` to the folder containing `Data/`, for example `Sys.setenv(STUDY3_DIR = "C:/Research/Study3-Local")`.

- **Big Five** — Download the [2014 Big Five Personality Test archive](https://openpsychometrics.org/_rawdata/BIG5.zip) and save it in `Data/` as `BigFive.zip`. Leave it zipped.
- **PTSD and depression** — Download [Duek et al.’s network](https://osf.io/85x7a/download) as `network4_phq.rdata` in `Data/`. Run the code below from the repository root to export the edge weights as `Duek.csv`.
- **OCD and depression** — Install `MPsychoR` with `install.packages("MPsychoR")`. The script loads the `Rogers` dataset from the package.

```r
data_dir <- file.path(Sys.getenv("STUDY3_DIR", "Study3-Local"), "Data")
load(file.path(data_dir, "network4_phq.rdata"))
write.csv(s4_phq$graph, file.path(data_dir, "Duek.csv"))
```

Run [Study3.R](05-Empirical-Study-3/Study3.R) to save a new `Study3-Results.csv` alongside the `Data/` folder.

## R package

The [OverTools](07-Software/OverTools/) package implements the Overlap-Reward Modularity (`Qorm()`), the Walktrap-Guided Overlap Search (`WOS()`) and the Walktrap with overlapping symptoms (`WalkOv()`), and plots networks with overlapping communities (`plotOverlap()`). From the repository root, install it with `install.packages("07-Software/OverTools", repos = NULL, type = "source")` (Windows requires [Rtools](https://cran.r-project.org/bin/windows/Rtools/)).

## Shiny app

From the repository root, run `shiny::runApp("07-Software/ShinyApp")`.
