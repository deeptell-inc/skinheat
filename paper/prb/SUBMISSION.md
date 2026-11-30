# PRB submission package — "Exact exponential heat rectification from the Liouvillian skin effect"

Regular article for Physical Review B, built from the PRL Letter and its Supplemental Material (both integrated into one main text; no Supplemental Material) and revised on 2026-11-27 and 2026-11-30 (panel corrections; interacting chain rewritten from the t = 100/J series). Nothing here has been submitted.

| File | Purpose |
|---|---|
| `main.tex`, `main.pdf`, `main.bbl` | Article: REVTeX 4.2 `prb` reprint, 12 pages, 9 sections, 4 figures, 4 tables, 53 references; abstract about 300 words |
| `refs.bib`, `figures/fig1–4.pdf` | Bibliography (all entries verified) and figures (regenerate with `../make_figures.py`) |
| `RESUBMISSION-CHANGES.md` | Text for the resubmission form: response (no reviewer comments were issued for LX20531; states that the claim on interactions is withdrawn) and numbered list of changes |
| `cover_letter.tex`, `cover_letter.pdf` | Summary, why PRB, **disclosure of the PRL submission LX20531**, five suggested referees, data statement |

## Data Availability Statement (submission form)

> The data that support the findings of this article, including the matrix-product-state time series behind Fig. 3, are publicly available on Zenodo [52]. The code used to generate and analyse the data and the scripts that regenerate every figure from the stored data files are available from Refs. [52,53].

## Checklist
- [x] Compiles with pdflatex + bibtex, 0 errors, 0 undefined references, 0 overfull boxes
- [x] Hygiene grep (`corrected|earlier (revision|draft)|previously reported|referee|phase-1|Letter|Supplemental`) on `main.tex`: no hits
- [x] Previous APS submission disclosed in the cover letter (LX20531)
- [x] `make check`: every quoted number recomputed from the data and found in `main.tex` (see `number-check.md`)
- [ ] Authors: read the final PDF and redo the verification stated in the AI use disclosure (the text changed on 2026-11-27 and 2026-11-30)
- [ ] Authors: confirm the changed experimental proposal (Sec. VIII, Table IV) and the withdrawal of the claim on interactions
- [ ] Zenodo: a new version must be published before submission. Record 23801927 (2026-10-30) holds the old figures and numbers and the LaTeX sources; the tarball for version 0.2.0 is prepared (`make zenodo` builds `../submission-bundle/zenodo/skinheat-v0.2.0.tar.gz` with the t = 100/J runs, without manuscript files, and validates the metadata offline). Publishing it as a new version of the existing record is the authors' step; the article cites the concept DOI and names v0.2.0
- [ ] GitHub: local commits since 2026-11-27 are not pushed
- [ ] arXiv: after publication (submission limit)
- [ ] Confirm the current affiliations of the suggested referees (Yoshida, Yokomizo in particular) in the submission form
