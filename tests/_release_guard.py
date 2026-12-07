"""Shared assertions about what may and may not reach the public remote.

Three suites used to assert that **no git remote is configured at all**, which
was the right guard while publication was forbidden. The author has since
authorised publication, so that assertion would now forbid the very thing it
was asked to permit.

The purpose underneath it survives, and is in fact sharper now that a public
remote exists:

1. The working branch must not be pushed. Its history contains a named
   supervisor's private scientific review, committed in `fe0f588` and
   `3011320`, so pushing the branch would publish that review permanently in
   history regardless of any later deletion.
2. The public release must therefore be a curated snapshot on `main`, and the
   confidential paths must not appear in whatever is published.

These helpers are shared so the three suites assert the same thing in the same
way, and so the reasoning lives in one place.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

#: Paths that must never reach the public remote, and why.
CONFIDENTIAL = {
    "docs/review": "a named third party's private scientific review, verbatim",
    "docs/stage10_response_to_reviewer.md": "the response to that review",
}

WORKING_BRANCH = "scientific-revision-medvedeva"


def _git(args: list[str], root: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["git", *args], cwd=root,
                          capture_output=True, text=True)


def check_release_safety(check, root: Path) -> None:
    """Assert the working branch is unpublished and still the working branch.

    `check` is the calling suite's own one-line assertion function, so output
    and failure handling stay with that suite.
    """
    branch = _git(["rev-parse", "--abbrev-ref", "HEAD"], root).stdout.strip()
    check(branch == WORKING_BRANCH,
          f"still on the working branch (on: {branch})")

    # The working branch must have no upstream. A remote may exist -- the
    # public repository is a legitimate remote -- but this branch must not
    # track it, because its history carries confidential correspondence.
    up = _git(["rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}"],
              root)
    check(up.returncode != 0,
          "the working branch has no upstream, so it cannot be pushed by "
          "accident")

    # Whatever any remote has for this branch, it must not be our history.
    for remote in _git(["remote"], root).stdout.split():
        ls = _git(["ls-remote", "--heads", remote, WORKING_BRANCH], root)
        check(ls.returncode != 0 or ls.stdout.strip() == "",
              f"the working branch is not present on remote {remote!r}")

    # The confidential paths must be absent from the published snapshot. If a
    # remote exists, check what it actually holds on main.
    for remote in _git(["remote"], root).stdout.split():
        head = _git(["ls-remote", "--heads", remote, "main"], root)
        if head.returncode != 0 or not head.stdout.strip():
            continue
        sha = head.stdout.split()[0]
        tree = _git(["ls-tree", "-r", "--name-only", sha], root)
        if tree.returncode != 0:
            continue  # the remote objects are not fetched; nothing to assert
        listed = tree.stdout.splitlines()
        for path, why in CONFIDENTIAL.items():
            leaked = [f for f in listed
                      if f == path or f.startswith(path.rstrip("/") + "/")]
            check(not leaked,
                  f"{path} is absent from the published snapshot ({why})"
                  + (f" -- LEAKED: {leaked[:3]}" if leaked else ""))
