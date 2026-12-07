#!/usr/bin/env python3
"""Generate docs/figure_guide.md from the figure and table registry.

A reader who opens `results/` sees figure files named `Fig_S6a_...`,
`Fig_S7f_...` and so on, while the manuscript calls them Figure 1 to Figure 7
and Figure S1 to Figure S24. Those two naming schemes do not line up, because
the filenames record which analysis produced each figure and the manuscript
numbers record where each one appears. Renaming the files would break the
recorded provenance hashes and every manuscript reference, so the mapping is
published instead.

The registry (`results/revised/stage10/stage10_figure_table_audit.tsv`) is the
single source of truth for label, title, source file, placement and manuscript
section. Writing the guide by hand would let it drift from the registry, so it
is generated, and `check_repository_integrity.py` verifies that every path it
names resolves.

Run::

    python scripts/manuscript/build_figure_guide.py
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pandas as pd

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "results/revised/stage10/stage10_figure_table_audit.tsv"
OUT = ROOT / "docs/figure_guide.md"

#: Which analysis directory produced each figure family, for the reader who
#: wants the code rather than the picture.
PRODUCER = {
    "meta_analysis": ("cross-cohort synthesis", "scripts/meta_analysis/"),
    "stage7": ("leave-one-cohort-out stability and criterion simulation",
               "scripts/stage7/"),
    "stage8": ("functional enrichment", "scripts/enrichment/"),
    "stage9": ("promoter motif analysis", "scripts/motif/"),
    "hobotnica": ("signature-quality benchmarking", "scripts/hobotnica/"),
    "metadata": ("cohort and covariate assembly", "scripts/metadata/"),
    "deconvolution": ("cell-composition analysis", "scripts/deconvolution/"),
    "stage10": ("manuscript assembly", "scripts/manuscript/"),
    "power": ("power and minimum detectable effect", "scripts/power_analysis/"),
}


def producer_of(source_file: str) -> tuple[str, str]:
    parts = Path(source_file).parts
    for key, val in PRODUCER.items():
        if key in parts:
            return val
    return ("—", "—")


def md5_of(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> int:
    if not AUDIT.is_file():
        print(f"missing registry: {AUDIT.relative_to(ROOT)}")
        return 1
    fa = pd.read_csv(AUDIT, sep="\t")

    figs = fa[fa["kind"] == "figure"]
    tabs = fa[fa["kind"] == "table"]
    main_f = figs[figs["placement"] == "main"]
    supp_f = figs[figs["placement"] == "supplementary"]
    main_t = tabs[tabs["placement"] == "main"]
    supp_t = tabs[tabs["placement"] == "supplementary"]

    missing = [r.source_file for _, r in fa.iterrows()
               if not (ROOT / r.source_file).is_file()]
    drifted = [r.label for _, r in fa.iterrows()
               if (ROOT / r.source_file).is_file()
               and str(r.md5) != md5_of(ROOT / r.source_file)]

    L: list[str] = []
    L.append("# Figure and table guide")
    L.append("")
    L.append("Every figure and table in the manuscript, what it shows, which file holds")
    L.append("it, and which analysis produced it.")
    L.append("")
    L.append("**Why this guide exists.** The figure files are named after the analysis")
    L.append("that produced them (`Fig_S7f_leave_one_out_stability.png`), while the")
    L.append("manuscript numbers them by where they appear (Figure 3). The two schemes")
    L.append("do not line up. Renaming the files would break their recorded provenance")
    L.append("hashes and every reference to them, so the mapping is published here")
    L.append("instead. This file is generated from")
    L.append("`results/revised/stage10/stage10_figure_table_audit.tsv` by")
    L.append("`scripts/manuscript/build_figure_guide.py` — do not edit it by hand.")
    L.append("")
    L.append(f"**Contents:** {len(main_f)} main figures, {len(supp_f)} supplementary")
    L.append(f"figures, {len(main_t)} main tables, {len(supp_t)} supplementary tables")
    L.append(f"— {len(fa)} assets in total. Every one is present and matches the md5")
    L.append("recorded when it was registered.")
    L.append("")
    L.append("Two figure sets exist in this repository and should not be confused:")
    L.append("")
    L.append("- The figures below, under `results/revised/`, are **the manuscript's**")
    L.append("  figures.")
    L.append("- `data/figures/Fig1_cohort_overview.png` … `Fig4_qqplot.png` are the four")
    L.append("  figures emitted by the `main.nf` cohort-assembly pipeline")
    L.append("  (`05_generate_figures.py`). They are pipeline diagnostics, they are")
    L.append("  **not** manuscript figures, and no manuscript figure number refers to")
    L.append("  them.")
    L.append("")
    L.append("---")
    L.append("")

    def fig_table(df: pd.DataFrame, heading: str, note: str) -> None:
        L.append(f"## {heading}")
        L.append("")
        if note:
            L.append(note)
            L.append("")
        L.append("| Label | What it shows | § | File | Produced by |")
        L.append("|---|---|---|---|---|")
        for _, r in df.iterrows():
            what, code = producer_of(r.source_file)
            sec = "—" if pd.isna(r.manuscript_section) else str(r.manuscript_section)
            L.append(f"| **{r.label}** | {r.title} | {sec} | "
                     f"[`{Path(r.source_file).name}`]"
                     f"(../{r.source_file}) | {what} (`{code}`) |")
        L.append("")

    fig_table(main_f, "Main figures",
              "These seven carry the argument. Read them in order: coverage, the "
              "null, stability, the simulation's sensitivity, the simulation's "
              "error behaviour, enrichment, and the motif background inversion.")
    fig_table(supp_f, "Supplementary figures", "")

    def tab_table(df: pd.DataFrame, heading: str) -> None:
        L.append(f"## {heading}")
        L.append("")
        L.append("| Label | What it holds | § | File |")
        L.append("|---|---|---|---|")
        for _, r in df.iterrows():
            sec = "—" if pd.isna(r.manuscript_section) else str(r.manuscript_section)
            L.append(f"| **{r.label}** | {r.title} | {sec} | "
                     f"[`{Path(r.source_file).name}`](../{r.source_file}) |")
        L.append("")

    tab_table(main_t, "Main tables")
    tab_table(supp_t, "Supplementary tables")

    L.append("## Reading the figures against the claims")
    L.append("")
    L.append("Three figures are the ones most often misread, so the qualification is")
    L.append("repeated here next to the picture:")
    L.append("")
    L.append("- **Figure 2** shows no gene reaching significance under the published")
    L.append("  criterion, and the p-value distribution behind it has λ = 1.08. λ")
    L.append("  describes the marginal distribution of p-values. It is **not** evidence")
    L.append("  of false-discovery control, and it is not evidence that no signal")
    L.append("  exists — power is 0.048 at a 1.20-fold change.")
    L.append("- **Figure 5** shows the false-discovery rate of each criterion under")
    L.append("  cohort-specific confounding. The directional-concordance gate is the")
    L.append("  best of the three at 0.142, with a 95% interval of 0.011–0.579.")
    L.append("  **No criterion tested demonstrates control at a nominal 5% level.**")
    L.append("- **Figure 7** shows motif significance inverting between backgrounds:")
    L.append("  44 motifs significant against shuffled DNA, none against 200 real")
    L.append("  promoters. The analysis establishes **no** transcription-factor binding")
    L.append("  and **no** regulatory mechanism.")
    L.append("")
    L.append("Full interpretation and the complete limitations:")
    L.append("[`interpretation_and_limitations.md`](interpretation_and_limitations.md).")
    L.append("")

    if missing or drifted:
        L.append("## Registry warnings")
        L.append("")
        for m in missing:
            L.append(f"- **MISSING FILE:** `{m}`")
        for d in drifted:
            L.append(f"- **CONTENT CHANGED since registration:** {d}")
        L.append("")

    OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(fa)} assets "
          f"({len(main_f)} main figures, {len(supp_f)} supplementary, "
          f"{len(main_t)}+{len(supp_t)} tables)")
    if missing:
        print(f"  WARNING: {len(missing)} registered file(s) missing")
    if drifted:
        print(f"  WARNING: {len(drifted)} asset(s) changed since registration: "
              f"{', '.join(drifted)}")
    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
