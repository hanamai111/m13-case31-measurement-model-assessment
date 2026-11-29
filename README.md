# Case 31 Measurement Model Assessment

Han Mai · IBM 6500 · Cal Poly Pomona

The Quarto source runs the original two-factor CFA and the documented estimator and discriminant-validity checks. The HTML embeds report resources. The repository includes aggregate CSV outputs. Rendering writes fresh tables to `results/`. In the private ZIP, the supplied tables and figures are grouped in `results/` and `figures/`.

Install R, Quarto, and the R packages `haven`, `lavaan`, `knitr`, `rmarkdown`, `ggplot2`, and `semTools`. Authorized readers can obtain both original SAV files through the Canvas links in the report. Place them in `data/` or set `CASE31_DATA_DIR` to their directory. No respondent-level data are distributed.

```sh
quarto render Han-Mai-M13-Case31-Measurement-Model-Assessment.qmd --to html
```
