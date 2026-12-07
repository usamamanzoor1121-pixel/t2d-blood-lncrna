# CR-04 — the one hard-coded absolute path in revision code

`scripts/manuscript/build_journal_suitability_matrix.py` contains:

```python
OUT = pathlib.Path("D:/T2D_lncRNA_Standalone/results/revised/"
                   "manuscript_reconstruction/journal_selection/"
                   "journal_suitability_matrix.csv")
```

Every sibling script in that directory already resolves its root correctly:

```python
ROOT = pathlib.Path(__file__).resolve().parents[2]
```

**Minimal correction — recorded, not applied:**

```python
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = (ROOT / "results/revised/manuscript_reconstruction"
            / "journal_selection/journal_suitability_matrix.csv")
```

This changes no output byte — the file written is identical — and makes the
script runnable from any checkout. It is recorded here rather than applied
because Part 10 of this stage's brief restricts this stage to recording
defects and proposing corrections.

## The other absolute-path hits, and why they are left alone

| Location | Path | Why not changed |
|---|---|---|
| `README.md`, `install_nextflow.sh`, `run_nextflow.sh`, `setup_env.sh` | `/mnt/d/T2D_lncRNA_Standalone` | Already in the public repository. Worth fixing as part of the README rewrite (checklist item 7), not separately |
| `results/revised/stage14/baseline_audit.md` | `D:\T2D_lncRNA_Standalone` | A historical audit record. Records should not be rewritten |
| `results/revised/stage15/stage15_baseline_audit.md` | `D:/T2D_lncRNA_Standalone/results/revised/` | Same |

**No `C:\Users\<name>` path exists anywhere in the repository.** No personal
directory, username or home path would be exposed by a release.
