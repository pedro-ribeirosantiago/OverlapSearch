# Walktrap Overlap Search

Open 01-Manuscript/Manuscript.Rmd in RStudio and knit to PDF. The supplied PDF and seven PNGs are the archived manuscript versions, including the preferred Figure 6. Keep the .bib, .csl, .sty and Figures directory together. No simulations are needed to knit. Use R, Pandoc and a LaTeX distribution such as TinyTeX.

## Reproduction

Use Rscript or Source on individual scripts. R 4.5.3 was used for testing. Principal packages include rmarkdown, bookdown, rticles, knitr, ggplot2, ggh4x, qgraph, igraph, EGAnet, GenOrd, MPsychoR, CliquePercolation, Rcpp and rstudioapi. Full simulation runs also need a C++ compiler. On Windows use matching Rtools.

- 02-Algorithms contains the shared scoring, search and plotting code. Keep the numbered folders together.
- 03-Simulation-Study-1 contains Simulation1.R and the saved workspace and condition tables. Figure3.R calculates perfect recovery from Omega equal to one in the workspace. The historical CSV perfect columns use the older tie rule.
- 04-Simulation-Study-2 contains Simulation2.R and two separate analyses. Simulation2-ANOVA.R reads Simulation2.RData and reproduces the reported pooled Omega ANOVA excluding method as a predictor. This workspace lacks strict placement measures.
- Simulation2-Analysis.R creates the Detailed and Summary CSVs from 07-Software/ShinyApp/study2_results.rds, a separate run with 129,600 networks per method. It reports strict sensitivity and specificity in percent. Sensitivity is undefined without true overlap. The strict results differ from the manuscript, including WOS specificity of 88.89% versus 89.8%. These files cannot be treated as the exact source of the published draft figures. Do not merge the runs. Set STUDY2_DETAIL to the absolute path of a compatible strict detailed CSV to analyse another run.
- Full simulation scripts are computationally expensive and save new output under Rerun. The archived data remain separate. Load historical RData into a fresh environment to avoid replacing objects.
- 05-Empirical-Study-3/Study3.R uses BigFive.zip, the Duek weight matrix and MPsychoR::Rogers. The output is Study3-Results.csv. Data sources are https://openpsychometrics.org/_rawdata/BIG5.zip and https://osf.io/48m2t/ and https://doi.org/10.1017/S0033291716003287.
- 06-Supplementary-Materials/SupplementaryNote1.R walks through the five-node calculation.
- 01-Manuscript/Figures contains every figure script. Figures 1 and 2 illustrate the models and fuzzy modularity. Figure 3 uses Study 1. Figures 4 and 5 use the strict Study 2 run described above. Figure 6 calls Study3.R and can differ cosmetically from the archived PNG. SupplementaryFigure1.R draws the worked example. Rebuilt plots go to Figures/Rebuilt or the FIGURE_DIR environment variable.
- 07-Software/ShinyApp contains the app source and the strict data file. Run shiny::runApp("07-Software/ShinyApp") from FINAL. The app uses shared files in sibling folders. Additional packages include shiny, shinyjs, DT and zip. No OverTools package is bundled.
