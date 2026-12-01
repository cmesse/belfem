# A per-commit gate for source comments

**Date:** 2026-12-01
**Purpose:** block commits whose added comments carry history or provenance, so the sweeps of 2026-11-30 are not
needed again.
**Module:** `scripts/check_comments.py`; `doc/commenting_guidelines.md` §13-14, `CLAUDE.md`, session-close skill
**AIs involved:** Claude (plan, code, tests); plan jury and two code jury rounds: Codex `gpt-6.1-terra` (high, then
xhigh), Grok `grok-4.7` (high, then xhigh)
**Status:** committed; the hook is opt-in (`--install-hook`) and not installed by anything
**Plan:** `todo/comment_check_gate.md`

## What changed

* `scripts/check_comments.py` lexes the new version of every changed file (C/C++, Fortran free and fixed form, CMake,
  Python, shell) and checks only the comment text of added lines. Blocks: AI tools and the jury, round labels,
  `DR-`/`INC-`/`L-` IDs, `tmp/` paths, devlog and `todo/` references outside an owned `TODO(` comment, plan labels,
  `Mutation:` notes, ISO dates, "before the fix". Warnings: wording with other uses, reviewer, short dates, runs of new
  comment lines over three (one in `tests/`) without a citation or table. Modes: working tree (untracked files
  included), `--staged`, `--rev A[..B]`.
* `--install-hook` writes a pre-commit hook to the shared hooks directory; it refuses a foreign or symlinked hook and a
  set `core.hooksPath`, and passes if python3 or the checker is missing.
* §13 of the guidelines, `CLAUDE.md` and the session-close skill name the script instead of the pasted grep.

## Measured

* `--self-test`: 92 fixtures, each pattern needed by at least one (a mutation pass deletes each pattern in turn).
* Every commit since v0.9.0 replayed with `--rev c~1..c` (330 commits): 69 blocks, all read: dated decisions, plan
  labels, `todo/` pointers, a `DR-` ID, 30 `Mutation:` notes; none false. The tree after the sweeps: 0 blocks.
* Temp repository with the hook: first commit, `git commit -- path`, partial staging, rename with and without edit,
  deletion, a worktree whose branch lacks the checker, a source line `++ counter;`, a spaced non-ASCII path, a symlinked
  hook.

## Audit

Plan jury: the date and `Mutation` patterns false-blocked live comments (`around 1`, `// §1.4 Mutation`); the replay
oracle could not be run as specified; hook and git plumbing hazards. Folded in before coding. Code jury round 1: no P0;
P1 lexer desyncs (prefixed char literals, spliced directive strings, text after bracket and docstring closers, `/* */`
in `.f90`, `${#x}`), diff parsing (`+++` lines from content, quoted paths, pathspecs after `chdir`), the `TODO(`
exemption reaching the next code line, `// /tmp/`. All fixed with fixtures. Round 2 (xhigh): no P0;
digit separators after `.` or an exponent and on directives (directives are now lexed as code), `TODO(` ownership by
the lexer's code lines, multi-line Python/CMake/shell strings, inline `/* */` in `.f90`, `../tmp/`; all fixed with
fixtures, 92 in total. Exchange `review_comment_check_gate`.

## Not covered

Lines added under an existing comment are not counted with it; mid-line plan labels (`O4:`, `D5`) are not detected;
shell heredocs; the hook checks the default paths only.
