# A blocking per-commit gate for source comments

**Date:** 2026-12-01
**Purpose:** turn the pre-commit grep of `doc/commenting_guidelines.md` §13 into a script that blocks a commit
whose added comments carry history or provenance, so that the sweeps of 2026-11-30 (about 5 000 lines) are not needed
again.
**Module:** `scripts/` (tooling), `doc/commenting_guidelines.md`, `.claude/skills/{session-close,code-with-jury}`, `CLAUDE.md`
**AIs involved:** Claude (plan, code); plan and code jury: Codex, Grok
**Status:** DONE 2026-12-01: plan jury and two code jury rounds folded in, committed
(`devlog/dl20261201_comment_check_gate.md`). O1: opt-in.

## 1. Gap

| | today | wanted |
|---|---|---|
| detection | a grep pipeline pasted from §13 | `scripts/check_comments.py`, same patterns, run by the skills and an optional hook |
| what counts as a comment | any added line containing `//`, `/*`, or starting with `*`, `!`, `#` (§13): matches `"http://..."` strings, `#include`, `#pragma`, `!$omp` | the comment text only, found by scanning the new file with a lexer per language; string and character literals, preprocessor and compiler directives excluded |
| verdict | every hit is a candidate | two classes: **block** (names of AI tools or reviewers, jury, round N, DR-/INC-/L- IDs, `tmp/` paths, devlog or todo references, plan labels `R3:`, `Mutation`, dates) and **warn** (previously, used to, no longer, was changed, regression for; new blocks longer than three lines without a citation or table; test comments longer than one line) |
| when it runs | when someone remembers | session-close and code-with-jury name the command; `--install-hook` adds an opt-in pre-commit hook to the shared hooks directory |

## 2. Design

* `scripts/check_comments.py [--staged | --rev REV] [paths ...]`. Default: working tree against `HEAD`; `--staged`:
  index against `HEAD` (for the hook); `--rev`: `REV..HEAD`. Paths default to `src tests examples config` plus
  `CMakeLists.txt`; Markdown never.
* Added lines are taken from `git diff -U0` hunk headers (new-side line numbers). The new content of each file is read
  (working tree, or `git show :path` for `--staged`, `git show HEAD:path` for `--rev`) and scanned once by a lexer for its
  type: C/C++ (`//`, `/* */` across lines, string, raw-string and char literals, `#` directives), Fortran
  (`!` outside strings; `!$omp`, `!dir$`, `!$acc` excluded), CMake/Python/shell (`#` outside strings; shebang excluded).
  A line is checked if it is added and holds comment text; only that text is matched.
* Allowed: an owned `TODO` naming `todo/<task>.md` (§7) is not a `todo/` hit. The file's leading license block is skipped.
  `src/homology/{cl_Chain,cl_Cochain,cl_Cohomology,cl_Homology,cl_SimplicialComplex,fn_Smith}.*` are reported, never
  skipped (they are never edited by AI, so a hit there is a human's and is shown as warn only).
* Length warnings: a run of consecutive added comment lines (one block) longer than three lines without an author-year
  citation, `§`, `Eq.`, or a table row (`|`); under `tests/`, longer than one line. Warn only: a contract cannot be
  detected by pattern.
* Output `path:line: block|warn: <pattern> | <comment text>`; exit 1 if any block, 0 otherwise, 2 on usage or git
  error. `--warn-as-error` makes warnings block.
* `--self-test` runs embedded fixtures: each block and warn pattern fires once on a fixture and stays quiet on a near
  miss (`permutation`, `level-2`, `refused to`, `"http://x"`, `#include`, `!$omp`, a citation block of five lines).
* `--install-hook` / `--uninstall-hook`: pre-commit hook in `git rev-parse --git-common-dir`/hooks (all worktrees), marker
  `belfem-comment-check`, refuses to overwrite a foreign hook; the hook runs `--staged` on the staged paths and blocks
  on exit 1. Bypass is git's own `--no-verify`.

## 3. Steps

- [x] **R1** the script with `--self-test` (92 fixtures, mutation pass).
- [x] **R2** ~~the 62 grep hits as oracle~~ (the grep counts strings and directives): every commit since v0.9.0 with
  `--rev c~1..c`, 69 blocks read by hand, none false; the tree after the sweeps has zero blocks.
- [x] **R3** §13 and §14 of the guidelines, `CLAUDE.md` §Comments, session-close and code-with-jury name the script
  instead of the grep.
- [x] **R4** code jury (two rounds); devlog; commit; push to both remotes.

## 4. Risks

* A lexer that misreads a string as a comment blocks a valid commit (false block) or misses one (false pass); the
  self-test covers literals, raw strings, block comments opening and closing on one line, and `//` inside `/* */`.
* Dates in physics data comments (`NIST 2019-03`?): the date pattern needs `YYYY-MM`; a citation with a year alone does
  not match. A hit with a real reason can be reworded; the hook is opt-in and `--no-verify` exists.
* Gate: `--self-test` passes and fails under a mutation of each pattern (one-off, by hand); R2 reproduces the hit
  count of the grep on the pre-sweep tree.

## 5. Open questions

- [x] **O1** opt-in, like the auto-review hook.
