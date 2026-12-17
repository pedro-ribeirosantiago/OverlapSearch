# Walktrap-Guided Overlap Search

Overlapping community detection algorithms can identify symptoms that belong to more than one community in a psychological network. Existing approaches, such as Clique Percolation, rely on fuzzy modularity, which favours an overlapping assignment only when a symptom is almost equally associated with two communities. Psychological theory and research, however, suggest that overlapping symptoms are substantively, but not necessarily equally, associated with multiple psychopathologies.

To address this, we developed the **Overlap-Reward Modularity (Q<sub>ORM</sub>)**, a modularity extension for evaluating overlapping and non-overlapping community assignments, and the **Walktrap-Guided Overlap Search (WOS)**, an algorithm for detecting overlapping communities.

- [Study 1](03-Simulation-Study-1/) (simulation) tested whether Q<sub>ORM</sub> favours the true community assignment.
- [Study 2](04-Simulation-Study-2/) (simulation) compared WOS with the Walk-OV algorithm and the top 20% bridge strength centrality.
- [Study 3](05-Empirical-Study-3/) (empirical) applied all three methods to personality and mental health data.
