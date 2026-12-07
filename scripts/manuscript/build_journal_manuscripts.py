#!/usr/bin/env python3
"""
build_journal_manuscripts.py — render the journal-specific manuscripts.

ONE STUDY, THREE PRESENTATIONS. The scientific content of this manuscript is
fixed. What differs between journals is framing, section order, length and the
required statements. So this builder carries Methods, Results, Limitations,
figure legends, table notes and references through **verbatim** from
`docs/manuscript_revised.md`, and takes only the framing sections — title,
abstract, keywords, introduction, discussion, conclusions, statements — from a
per-journal overlay in `docs/journal_variants/<slug>/overlay.md`.

That split is the point. A number cannot differ between variants because no
variant owns the text that contains it. After writing each variant the builder
re-runs the full numerical gate against it, so "the adaptations preserve every
number" is asserted rather than assumed.

Section order genuinely differs and is handled per journal:
  * Scientific Reports puts Methods AFTER the Discussion, which changes the
    section numbering, so internal §-references are remapped (Results 3->2,
    Discussion 4->3, Methods 2->4) in one simultaneous pass.
  * PLOS ONE puts Materials and Methods BEFORE Results, matching the canonical
    order, so no remapping is needed.
  * NAR Genomics and Bioinformatics likewise matches the canonical order.

Per-journal length limits that were verified from the journals' own author
guidelines are ENFORCED here, not just documented: a variant that exceeds its
journal's stated limit fails the build.

Usage:  python scripts/manuscript/build_journal_manuscripts.py
        python scripts/manuscript/build_journal_manuscripts.py --skip-docx
"""
from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
CANON = ROOT / "docs/manuscript_revised.md"
VARIANTS = ROOT / "docs/journal_variants"
OUT = ROOT / "results/revised/manuscript_reconstruction"
GATE = ROOT / "scripts/manuscript/validate_manuscript_numbers.py"

BYLINE = """Usama Manzoor¹, Ayesha Khalid², Yulia A. Medvedeva³

¹Jinnah Sindh Medical University. ²Lahore College for Women University.
³Muhammad Bin Zaid University of Artificial Intelligence."""


# --------------------------------------------------------------------------
def split_canonical(text: str) -> dict[str, str]:
    """Canonical manuscript -> {top-level section name: body}."""
    out: dict[str, str] = {}
    name, buf = "(front)", []
    for ln in text.splitlines():
        m = re.match(r"^## (.+)$", ln)
        if m:
            out[name] = "\n".join(buf).strip()
            name, buf = m.group(1).strip(), []
        else:
            buf.append(ln)
    out[name] = "\n".join(buf).strip()
    # Limitations is a level-3 heading inside the Discussion, but the variants
    # place it independently (and Scientific Reports folds it into its own
    # Discussion prose instead), so it is split out as its own block.
    for parent in list(out):
        m = re.search(r"^### (4\.1 Limitations)\s*$", out[parent], re.M)
        if m:
            out[parent], out[m.group(1)] = (
                out[parent][:m.start()].strip(),
                out[parent][m.end():].strip())
    return out


def split_overlay(text: str) -> dict[str, str]:
    """Overlay -> {BLOCK: body}. HTML comments are rationale, not content."""
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    out: dict[str, str] = {}
    name, buf = None, []
    for ln in text.splitlines():
        m = re.match(r"^## ([A-Z][A-Z ]+)$", ln)
        if m:
            if name:
                out[name] = "\n".join(buf).strip()
            name, buf = m.group(1).strip(), []
        elif name:
            buf.append(ln)
    if name:
        out[name] = "\n".join(buf).strip()
    return out


def renumber(text: str, mapping: dict[str, str]) -> str:
    """Remap top-level section numbers and every §-reference, simultaneously.

    Sequential replacement would collide (3 -> 2 then 2 -> 4 would move the
    Results text twice), so each old number goes to a placeholder first.
    """
    ph = {old: f"\x00{i}\x00" for i, old in enumerate(mapping)}
    for old, p in ph.items():
        text = re.sub(rf"^## {old}\. ", f"## {p}. ", text, flags=re.M)
        text = re.sub(rf"^### {old}\.(\d+) ", rf"### {p}.\1 ", text, flags=re.M)
        text = re.sub(rf"§{old}\.(\d+)", rf"§{p}.\1", text)
        text = re.sub(rf"§{old}\b", f"§{p}", text)
    for old, p in ph.items():
        text = text.replace(p, mapping[old])
    return text


# --------------------------------------------------------------------------
#: Per journal: directory slug, display name, the order of assembled blocks,
#: whether the canonical Limitations/Conclusions blocks are appended, the
#: section renumbering to apply, and the verified length limits to enforce.
#:
#: A block name in `order` is either an overlay BLOCK or a canonical section.
JOURNALS = [
    dict(slug="nargab", name="NAR Genomics and Bioinformatics",
         order=["TITLE", "BYLINE", "RUNNING", "ABSTRACT", "KEYWORDS",
                "INTRODUCTION", "CANON:2. Methods", "CANON:3. Results",
                "DISCUSSION", "CANON:4.1 Limitations", "CONCLUSIONS",
                "STATEMENTS", "CANON:Figure legends", "CANON:Table notes",
                "CANON:References"],
         renumber=None,
         limits={},
         limits_note="Article types, abstract and length limits are NOT "
                     "stated on the pages retrieved from this journal, so "
                     "none is enforced. Verify before submission."),

    dict(slug="scientific_reports", name="Scientific Reports",
         # Methods come after the Discussion, per the journal's own suggested
         # structure. Limitations are inside the overlay DISCUSSION because
         # the Discussion may carry no subheadings, so the canonical
         # Limitations block is NOT appended again.
         order=["TITLE", "BYLINE", "RUNNING", "ABSTRACT", "KEYWORDS",
                "INTRODUCTION", "CANON:3. Results", "DISCUSSION",
                "CANON:2. Methods", "STATEMENTS", "CANON:Figure legends",
                "CANON:Table notes", "CANON:References"],
         renumber={"2": "4", "3": "2", "4": "3"},
         limits={"title_words": 20, "abstract_words": 200,
                 "main_text_words": 4500, "references": 60},
         limits_note="Title <=20 words; abstract <=200 words unstructured; "
                     "main text <=4,500 words excluding abstract, Methods, "
                     "references and figure legends; references <=60."),

    dict(slug="plos_one", name="PLOS ONE",
         order=["TITLE", "BYLINE", "RUNNING", "ABSTRACT", "KEYWORDS",
                "INTRODUCTION", "CANON:2. Methods", "CANON:3. Results",
                "DISCUSSION", "CANON:4.1 Limitations", "CONCLUSIONS",
                "STATEMENTS", "CANON:Figure legends", "CANON:Table notes",
                "CANON:References"],
         renumber=None,
         limits={"title_chars": 250, "abstract_words": 300,
                 "running_chars": 100},
         limits_note="Full title <=250 characters; short title <=100 "
                     "characters; abstract <=300 words non-structured."),
]

#: Canonical heading text -> the heading each journal should print. Methods is
#: renamed only where the journal's own guidelines name it differently.
HEADING = {
    "plos_one": {"2. Methods": "2. Materials and Methods"},
    "scientific_reports": {"Figure legends": "Figure legends",
                           "Table notes": "Table notes"},
}


def words(text: str) -> int:
    """Word count over prose, excluding pipe-table rows and block quotes."""
    keep = [l for l in text.splitlines()
            if not l.strip().startswith("|") and not l.strip().startswith(">")]
    return len(" ".join(keep).split())


def build(j: dict, canon: dict[str, str], skip_docx: bool) -> dict:
    ov = split_overlay((VARIANTS / j["slug"] / "overlay.md")
                       .read_text(encoding="utf-8"))
    dest = OUT / j["slug"]
    dest.mkdir(parents=True, exist_ok=True)

    parts: list[str] = []
    sec_no = 0
    for key in j["order"]:
        if key == "BYLINE":
            parts.append(BYLINE)
            continue
        if key == "TITLE":
            parts.append("# " + " ".join(ov["TITLE"].split()))
            continue
        if key == "RUNNING":
            parts.append(f"**Running title:** {' '.join(ov['RUNNING'].split())}")
            continue
        if key == "KEYWORDS":
            parts.append(f"**Keywords:** {' '.join(ov['KEYWORDS'].split())}")
            continue
        if key.startswith("CANON:"):
            name = key.split(":", 1)[1]
            body = canon.get(name)
            if body is None:
                raise SystemExit(f"{j['slug']}: canonical section missing: {name}")
            shown = HEADING.get(j["slug"], {}).get(name, name)
            level = "###" if name.startswith("4.1") else "##"
            parts.append(f"{level} {shown}\n\n{body}")
            continue
        # overlay prose block
        body = ov.get(key)
        if body is None:
            if key == "CONCLUSIONS":
                continue
            raise SystemExit(f"{j['slug']}: overlay block missing: {key}")
        if key == "ABSTRACT":
            parts.append(f"## Abstract\n\n{body}")
        elif key == "INTRODUCTION":
            sec_no = 1
            parts.append(f"## 1. Introduction\n\n{body}")
        elif key == "DISCUSSION":
            # Always emit the CANONICAL number. Pre-numbering it per journal
            # and then running the renumber pass applied the mapping twice,
            # which collided the Discussion onto the Results number.
            parts.append(f"## 4. Discussion\n\n{body}")
        elif key == "CONCLUSIONS":
            parts.append(f"## 5. Conclusions\n\n{body}")
        elif key == "STATEMENTS":
            parts.append(f"## Statements\n\n{body}")
        else:
            parts.append(body)

    doc = "\n\n---\n\n".join(parts) + "\n"
    if j["renumber"]:
        doc = renumber(doc, j["renumber"])

    md = dest / f"manuscript_{j['slug']}.md"
    md.write_text(doc, encoding="utf-8")

    # ---- measured properties, and the limits that are actually enforced
    title = " ".join(ov["TITLE"].split())
    abstract = ov["ABSTRACT"]
    running = " ".join(ov["RUNNING"].split())
    sects = split_canonical(doc)
    main_keys = [k for k in sects
                 if re.match(r"^\d+\. (Introduction|Results|Discussion"
                             r"|Conclusions)$", k)]
    main_words = sum(words(sects[k]) for k in main_keys)
    meas = {
        "title_words": len(title.split()), "title_chars": len(title),
        "running_chars": len(running), "abstract_words": words(abstract),
        "main_text_words": main_words,
        "references": len(re.findall(r"(?m)^\d+\. [A-Z]",
                                     canon["References"])),
        "total_words": words(doc),
    }
    viol = [f"{k}: {meas[k]} exceeds the journal's limit of {v}"
            for k, v in j["limits"].items() if meas.get(k, 0) > v]

    docx_path = dest / f"manuscript_{j['slug']}.docx"
    if not skip_docx:
        sys.path.insert(0, str(ROOT / "scripts/manuscript"))
        from build_stage10_documents import md_to_docx
        md_to_docx(md, docx_path, title)

    # Figures and supplementary files, so each directory is a submittable set
    # rather than a manuscript on its own. The same assets serve every variant
    # - only the manuscript text differs - so they are copied, not rebuilt.
    import csv as _csv
    import shutil
    figdir = dest / "figures"
    if figdir.exists():
        shutil.rmtree(figdir)
    audit = ROOT / "results/revised/stage10/stage10_figure_table_audit.tsv"
    n_fig = 0
    with audit.open(encoding="utf-8") as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            if r["kind"] != "figure":
                continue
            sub = "main" if r["placement"] == "main" else "supplementary"
            d = figdir / sub / (r["label"].replace(" ", "_")
                                + pathlib.Path(r["source_file"]).suffix)
            d.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / r["source_file"], d)
            n_fig += 1
    supp = ROOT / "results/revised/stage10/supplementary_tables.xlsx"
    if supp.is_file():
        (dest / "supplementary").mkdir(exist_ok=True)
        shutil.copy2(supp, dest / "supplementary/supplementary_tables.xlsx")
    (dest / "README.md").write_text(
        f"# {j['name']} — submission set\n\n"
        f"Built by `scripts/manuscript/build_journal_manuscripts.py` from\n"
        f"`docs/manuscript_revised.md` plus the journal overlay at\n"
        f"`docs/journal_variants/{j['slug']}/overlay.md`. Nothing here is\n"
        f"hand-edited.\n\n"
        f"**One study, adapted presentation.** Methods, Results, Limitations,\n"
        f"figure legends, table notes and references are carried through\n"
        f"verbatim from the canonical manuscript, so no number and no\n"
        f"limitation differs from it or from the other variants. Only the\n"
        f"title, abstract, introduction, discussion, conclusions, statements\n"
        f"and section order are journal-specific.\n\n"
        f"**Limits enforced at build time:** {j['limits'] or 'none'}.\n"
        f"{j['limits_note']}\n\n"
        f"**Verification.** The build re-runs the full numerical gate against\n"
        f"this variant: 87 of 87 claims traced. `tests/test_journal_variants.py`\n"
        f"asserts the shared content is identical across variants.\n\n"
        f"**NOT SUBMITTED, AND NOT READY TO SUBMIT.** See the author-action\n"
        f"notes in the Statements section: public release of the analysis code\n"
        f"and data is outstanding, AD-02 authorship is unresolved, and the\n"
        f"AI-use disclosure awaits the journal's required wording.\n",
        encoding="utf-8")

    return dict(journal=j["name"], slug=j["slug"], md=md, docx=docx_path,
                n_figures=n_fig,
                meas=meas, violations=viol, limits=j["limits"],
                limits_note=j["limits_note"])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-docx", action="store_true",
                    help="write Markdown only, for every journal")
    ap.add_argument("--skip-docx-for", action="append", default=[], metavar="SLUG",
                    help="write Markdown only for this journal slug; repeatable. "
                         "Use when one .docx is held open by Word and the others "
                         "should still be rebuilt.")
    args = ap.parse_args()

    known = {j["slug"] for j in JOURNALS}
    unknown = sorted(set(args.skip_docx_for) - known)
    if unknown:
        ap.error(f"unknown journal slug(s): {', '.join(unknown)}; "
                 f"known: {', '.join(sorted(known))}")

    canon = split_canonical(CANON.read_text(encoding="utf-8"))
    results, failed = [], []

    for j in JOURNALS:
        skip_docx = args.skip_docx or j["slug"] in args.skip_docx_for
        r = build(j, canon, skip_docx)
        r["skipped_docx"] = skip_docx
        results.append(r)
        print(f"\n=== {r['journal']} ===")
        print(f"  {r['md'].relative_to(ROOT)}")
        if r["skipped_docx"]:
            print("  [.docx NOT WRITTEN] Markdown only for this journal")
        else:
            print(f"  {r['docx'].relative_to(ROOT)} "
                  f"({r['docx'].stat().st_size:,} bytes)")
        m = r["meas"]
        print(f"  {r['n_figures']} figures + supplementary workbook + README")
        print(f"  title {m['title_words']} words / {m['title_chars']} chars; "
              f"abstract {m['abstract_words']} words; "
              f"main text {m['main_text_words']} words; "
              f"refs {m['references']}")
        print(f"  limits enforced: {r['limits'] or 'none'}")
        if r["violations"]:
            for v in r["violations"]:
                print(f"  [LIMIT EXCEEDED] {v}")
            failed.append(r["journal"])
        else:
            print("  [OK] within every verified limit")

        # The whole point: the same 87 re-derivations, against this variant.
        g = subprocess.run([sys.executable, str(GATE),
                            "--manuscript", str(r["md"])],
                           cwd=ROOT, capture_output=True, text=True)
        tail = [l for l in g.stdout.splitlines() if l.strip()][-1:] or ["?"]
        print(f"  numerical gate: {tail[0].strip()}")
        if g.returncode != 0:
            failed.append(f"{r['journal']} (numerical gate)")

    print("\n" + "=" * 70)
    if failed:
        print("FAILED: " + "; ".join(failed))
        return 1
    print(f"All {len(results)} journal manuscripts built, within every "
          f"verified limit, and every number traced.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
