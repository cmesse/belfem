# The Post-Commit Auto-Review Loses Its Audit Where `flock` Is Missing

**Date:** 2026-12-12
**Purpose:** `scripts/cross_review.sh --quick` merges its audit under `flock(1)`, which stock macOS
does not have. The auditor runs and is paid for, then the script dies: nothing is merged and a P0 is
not flagged. Fix: the `mkdir` lock the jury merge already uses, shared by both paths, and a P0 flag
that does not depend on the lock.
**Module:** meta (tooling: `scripts/cross_review.sh`, `scripts/review_status.sh`)
**AIs involved:** Claude Opus 5.5 (plan, implementation); Codex + Grok (plan jury, code jury)
**Status:** CLOSED 2026-12-12. All steps done, gate passed, two code-jury rounds reconciled. DR-204.

> **Scope guards:**
> - In scope: the merge block of the `quick)` arm, the lock code of the `jury)` arm (moved into a
>   function, behaviour unchanged), the header comment at `:14-15`, and `review_status.sh`.
> - Out of scope: prompts, depths, the hook installer, the wrappers in `.claude/scripts/`, the
>   exchange-file format, stale-lock *breaking* (see O1).

## 1. Current Behaviour and How It Fails

Reproduced 2026-12-12 in a scratch clone with a stub Codex that reports a planted P0
(`/bin/bash scripts/cross_review.sh --quick <sha>`, macOS, no `flock` on PATH):

| Failure | Mechanism | Evidence |
|---|---|---|
| The run ends with `flock: command not found`, rc 127 | `flock -x 9` in the merge subshell, under `set -e` (`cross_review.sh:22`, `:246-255`) | executed |
| The audit is not merged; its receipt `autoreview_<sha12>_<tag>.md` is left behind | `collect` runs after the lock (`:249`) | executed |
| **The P0 is not flagged** | the append to `AUTOREVIEW_P0.flag` sits inside the same subshell (`:251-254`) | executed |
| Nobody sees any of it | the hook runs the script with `>/dev/null 2>&1` (`install_autoreview_hook.sh`, the `nohup` line) | source |
| `review_status.sh` then prints nothing and exits 1 | `9>>` created an empty `autoreview.md`; `grep` finds no `## commit` line, and `pipefail` + `set -e` end the script at the `LAST=` assignment (`review_status.sh:4`, `:12`) | executed |

**Bottom line:** one missing command turns the unattended review into a silent no-op, and breaks the
script that would have shown it.

## 2. Mechanism

- **`take_lock <name>`**, defined next to the `WORKDIR` trap: `mkdir "$EXDIR/.<name>.lock"`, retried
  once a second, at most `LOCK_TRIES=120` times; sets `LOCKDIR` on success (the EXIT trap at `:106`
  releases it), returns 1 on timeout. It must be called as a condition, because `set -e` would end the
  script with status 1 otherwise, and not in a subshell, because the trap reads `LOCKDIR`. `drop_lock` removes it. The jury arm calls `take_lock "$SLUG"`
  and keeps its message and `exit 3`.
- **Quick arm order: flag, lock, merge.** The P0 line is appended to `AUTOREVIEW_P0.flag` *before* the
  lock is requested. It is one `printf` of one short line on an append-mode descriptor, so it needs no
  lock, and a lock failure cannot hide a P0. If the flag itself cannot be written, the
  run fails like a lock timeout: rc 3, receipt kept, message in the log. Then `take_lock autoreview`, the header and `collect` to
  `autoreview.md`, `drop_lock`.
- **Lock timeout in the quick arm:** exit 3, receipt kept (the lock is taken before `collect`, as in
  the jury arm). The message goes to stderr **and** to `_cross_review.log`, because the hook discards
  stderr.
- **`review_status.sh`:** the `LAST=` pipeline tolerates a file without an entry, and the script
  lists every receipt by path: a non-empty one is a finished audit that was not merged, an empty one a
  review that is running or was interrupted. The lock directory is reported on its own line.

The lock name equals the jury lock name of a round with slug `autoreview`; both append to the same
file, so sharing the lock is correct.

Rejected: requiring `flock` from a package (the tool must work on a stock Mac); `lockf(1)` (BSD only);
dropping the lock (concurrent commits from two worktrees share one `autoreview.md` only if they share
a checkout, but two quick commits in one checkout do).

## 3. Steps

- [x] **R1** `cross_review.sh`: `take_lock` / `drop_lock`; the jury arm uses them.
- [x] **R2** `cross_review.sh`: the quick arm as in §2; header comment `:14-15`. (after: R1)
- [x] **R3** `review_status.sh`: the `LAST=` guard and the receipt count.
- [x] **R4** Gate (§4). (after: R1–R3)

The script is replaced by `rename(2)`, not edited in place: bash reads a running script from the file, so
an in-place edit would corrupt a round in progress.

On a machine that has `flock`, an old and a new quick run could overlap once, during the update, and
interleave one block. Accepted.

## 4. Gate

Claude runs it in a scratch clone with stub CLIs (`CODEX_BIN`, `GROK_BIN`), under `/bin/bash` 3.2 with
`PATH` holding no `flock`.

| ID | Check | Pass |
|---|---|---|
| G1 | `/bin/bash -n` and bash 5 `-n` on both scripts | rc 0 |
| G2 | `--quick` on a commit with the Codex parity and one with the Grok parity, clean stub | rc 0; one `## commit` block each; no receipt, lock or work directory left; no flag file |
| G3 | the same with a planted P0 | the flag file holds one line with the commit |
| G4 | five `--quick` runs with a planted P0 started together | five complete, uninterleaved blocks; five whole flag lines |
| G5 | a stale `.autoreview.lock`, planted P0 | rc 3; receipt kept; **flag written**; message in `_cross_review.log`; the foreign lock not removed |
| G6 | SIGTERM while holding and while waiting | own lock released; a foreign lock untouched |
| G6b | the flag path is not writable, planted P0 | rc 3; receipt kept and listed by `review_status.sh`; message in the log |
| G6c | `autoreview.md` is not writable | the same; the lock is released |
| G6d | the merge-by-hand command of the message | merges the receipt; `review_status.sh` is clean |
| G7a | two `--jury` rounds on one slug started together | rc 0, four entries |
| G7b | a stale jury lock | rc 3, receipts kept, nothing appended |
| G7c | `--quick` and `--jury` with slug `autoreview` together | both blocks whole |
| G8 | `review_status.sh` with no file, an empty file, a file with entries, leftover receipts | rc 0 and the right text each time |
| G9 | positive control: the unpatched script under G3 | fails as in §1 |

## 5. Open Questions

- **O1** Should a stale lock (the holder killed with SIGKILL) be broken automatically, by age or by
  holder pid? Proposal: no. It is the jury arm's existing policy, breaking a live lock interleaves
  records, and after R3 a stale lock is visible. Each later quick review then keeps its receipt, and a P0
  still raises the flag. The same holds for a signal in the instant between `mkdir` and the assignment
  of `LOCKDIR`.

## 6. Audit Trail

- `tmp/ai_exchange/review_autoreview_quick_lock.md`

  round 1, 2026-12-12 (Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high): folded in are the flag-write
  failure (Codex), the neutral receipt report (Codex), the call form of `take_lock`, the G6/G7 wording,
  the zero-receipt case and the shared-lock test (Grok).
