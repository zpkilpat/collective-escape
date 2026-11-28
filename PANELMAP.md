# Panel map

Which script writes which panel in the published version of the paper (4 main
figures, 9 SI figures). Multi-panel figures are assembled outside MATLAB; the
sources are in `compose/`.

## Main text

| Paper | File | Written by | Content |
|---|---|---|---|
| Fig. 1A | — | Illustrator | attack / flyby cartoon |
| Fig. 1B | `fig1B` | `make_fig1` | DDM sample paths |
| Fig. 1C | `fig1C` | `make_fig1` | naive vs discounting on shared noise |
| Fig. 1D | `fig1_panelD` | `python/make_fig1_panelD.py` | the three counts K, M, N |
| Fig. 2A–D | `fig2A`–`fig2D` | `make_fig2` (internal B, C, E, F) | dyad cascades, survival, frontier |
| Fig. 3A | `fig3A` | `make_fig3` | total survival correction, tail inset |
| Fig. 3B | `fig3D` | `make_fig3` | required α minus L∞(K), square-root color stretch |
| Fig. 4A | `fig4A_new` | `make_fig4` (`panelAnew`) | latency histogram + IG fit, rate inset |
| Fig. 4B | `fig4C` | `make_fig4` | calibration of λ_IG/T̄ against M; accumulator drawing from `compose/fig4_compose.tex` |
| Fig. 4C | `fig4D` | `make_fig4` | α̂(M) against the admissible optimum |
| Fig. 4D | `fig4D_modelcomp` | `fig_model_comparison_panel` | Bayes factors, Kass–Raftery scale |

## Supplement

| Paper | File | Written by | Content |
|---|---|---|---|
| Fig. S1A, B | `figS1A/B` | `make_figS1` | single-agent density, frontier (icons added externally) |
| Fig. S2A, B | `figS2A/B` | `make_figS2` | heuristic vs Bayesian fixed point |
| Fig. S2C | `figS2C` | **`make_fig2`** (internal D) | converged dyad correction λ(t) |
| Fig. S3A, B | `figS3A/B` | `make_figS3` | saturation ceiling, hump scaling |
| Fig. S4A, B | `figS4A`, `figS4C` | `make_figS4`, assembled in `compose/figS4_compose.tex` | pooling-count robustness |
| Fig. S5A, B | `figS5A/B` | `make_figS5` | over-discounting wedge, bootstrap density |
| Fig. S6A–C | `figS6A–C` | `make_figS6` | rate estimation and intervals |
| Fig. S7A–C | `figS7A–C` | `make_figS7` | area, headcount, density |
| Fig. S8 | `figS8` | `figS8_topology` (+ `figS8_Ksweep`, `graph_sim`) | safe-state cascades on four topologies |
| Fig. S9A | `fig3C` | `make_fig3` (`panelC`) | speed–accuracy frontier with and without discounting |
| Fig. S9B | `fig3E` | `fig3E_false_response` | fraction of false responses |

Fig. S2C is emitted by `make_fig2` because it shares that script's dyad
fixed-point solve; putting it in `make_figS2` would cost a second Volterra
sweep for one curve. `compose/build_si_composites.py` places SI panels at one
common scale so type prints at about 8 pt.
