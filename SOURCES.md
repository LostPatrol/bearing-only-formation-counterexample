# Sources and exact target

Jiacheng Shi and Daniel Zelazo, *Bearing-only Formation Control with Directed Sensing*, IACAS 2024, public one-page abstract. It proposes a sufficient condition on a more general directed graph.

> there must exist a subgraph that is a LFF graph

[Original abstract](https://connect-lab-technion.github.io/Publications/Shi_IACAS2024.pdf)

The abstract leaves the controller and graph quantifiers informal. This repository tests a precise interpretation: with the usual unweighted bearing-only feedback and unchanged leader and first follower, a spanning LFF subgraph would suffice for attraction even after adding sensing edges. An existence claim about another controller is a separate question. See [the construction](COUNTEREXAMPLE.md).

The subsequent journal article, *Extending the Leader–First Follower Structure for Bearing-Only Formation Control on Directed Graphs*, IEEE TCNS 13(1) (2026), 179–190, states the feedback in Eq. (9) and restricts Theorem 2 to ordered LFF graphs. This example adds an edge that creates a directed cycle. [Author-hosted article](https://connect-lab-technion.github.io/Publications/Shi_TCNS2025.pdf) · [Journal DOI](https://doi.org/10.1109/TCNS.2025.3626655)
