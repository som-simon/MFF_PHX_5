# Poznámky v LaTeXu – MFF UK

LaTeX rewrites of handwritten lecture notes from courses at the
**Faculty of Mathematics and Physics, Charles University (MATFYZ / MFF UK)**.

The scanned handwritten notes are transcribed faithfully (in Czech, keeping the original
wording, formulas and diagrams), with all drawings redrawn in TikZ and the most important
parts highlighted, so the notes are easier to read, search and study from.

## Subjects

| Folder | Subject | Status |
|--------|---------|--------|
| [`QM_I/latex`](QM_I/latex) | Kvantová mechanika I (2014/2015) | done – [`QM_I.pdf`](QM_I/latex/QM_I.pdf) |
| [`GeoMetody/latex`](GeoMetody/latex) | Geometrické metody teoretické fyziky I | done – [`GeoMetody.pdf`](GeoMetody/latex/GeoMetody.pdf) |
| [`JadroCastice/latex`](JadroCastice/latex) | Jaderná a částicová fyzika (NOFY029) – rozšířený výklad | done – [`JadroCastice.pdf`](JadroCastice/latex/JadroCastice.pdf) |
| [`Termo_I/latex`](Termo_I/latex) | Termodynamika a statistická fyzika I (NTMF043) – přednáška + cvičení | done – [`Termo_I.pdf`](Termo_I/latex/Termo_I.pdf) |
| [`MAT5/latex`](MAT5/latex) | Rovnice matematické fyziky (NOFY163) – studijní text podle sylabu | first draft – [`MAT5.pdf`](MAT5/latex/MAT5.pdf) |

## Structure

```
<Subject>/
└── latex/
    ├── <Subject>.tex   # main document
    ├── preamble.tex    # packages, colours, highlight boxes
    ├── parts/          # one .tex file per original handwritten document
    └── <Subject>.pdf   # compiled output
```

Only the `latex/` directories are tracked; the original scans are kept locally
(see [`.gitignore`](.gitignore)).

## Conventions in the documents

- **Blue boxes** – definitions
- **Red boxes** – theorems, postulates, lemmas, key statements
- **Green boxes** – worked examples
- **Orange frames** – the most important formulas
- *Grey italics in brackets* – faint pencil notes from the original
- **Purple "Vysvětlení" boxes** (GeoMetody, JadroCastice) – explanations added during the rewrite, not part of the original notes; based on P. Krtouš, *Geometrické metody ve fyzice*, resp. T. Davídek's lecture slides
- JadroCastice is not a literal transcription: the terse notes are rewritten as explanatory prose (motivation, meaning of formulas, skipped derivation steps), keeping every formula, number and sketch of the original
- **Teal text with *[oprava; orig.: …]*** (GeoMetody, JadroCastice)
- **Teal-framed "Graf: …" boxes** (JadroCastice) – plots of the physical models added during the rewrite (pgfplots, computed from the formulas in the text with realistic parameters), not part of the original notes
- Nuclide charts (valley of stability for each nuclear model) use measured data from the
  [IAEA LiveChart of Nuclides](https://nds.iaea.org/relnsd/) (NUBASE2020, AME2020, ENSDF).
  `JadroCastice/latex/data/fetch_data.py` downloads the raw tables, `make_charts.py` builds the
  `*.dat` files the document reads. – a definite mistake in the original notes, corrected; the original version is shown next to it
- Margin tags (e.g. `QM-I-7`) – page label of the original handwritten notes, for cross-checking

## Building

Requires a LaTeX distribution (MiKTeX or TeX Live) with `tcolorbox`, `tikz`, `physics`
and `titlesec`. From a subject's `latex/` directory run `pdflatex` twice (for the
table of contents):

```sh
cd QM_I/latex
pdflatex QM_I.tex
pdflatex QM_I.tex
```

## Disclaimer

These are transcriptions of personal lecture notes, not official course materials.
Some faint pencil annotations could only be read partially; when in doubt, check the
original page referenced in the margin.
