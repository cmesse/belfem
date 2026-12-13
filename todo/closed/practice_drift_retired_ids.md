# The Practice-Drift Checker Cannot See a Retired Codex Model Put Back Into Use

**Date:** 2026-12-12
**Purpose:** `doc/ai_collaboration_protocol.md` §9.1 keeps escape hatches and retired model ids on one
by-design line, and `scripts/check_practice_drift.py` excuses everything on that line everywhere. A
depth row that names a retired id therefore passes. Fix: a second anchored line for retired ids, which
excuses them in records only.
**Module:** meta (tooling: `scripts/check_practice_drift.py`, its mutation suite; protocol §9.1)
**AIs involved:** Claude Opus 5.5 (plan, implementation); Codex + Grok (plan jury, code jury)
**Status:** CLOSED 2026-12-12. All steps done, gate passed, two code-jury rounds reconciled. DR-205.

> **Scope guards:**
> - In scope: probe P2 of the checker, its self-test and mutation suite, the two anchored lines and
>   the paragraph after them in §9.1.
> - Out of scope: the wrappers' allowlists and defaults, the depth table's rows, the model pinned by
>   `cross_review.sh --quick` (O1), the three `gpt-5.4`/`gpt-5.5` ids reported as P2d INFO today.

## 1. Current Behaviour and How It Fails

| Case | Today | Why |
|---|---|---|
| A Codex row names a retired id | **passes** | the row itself puts the id into `declared` (`check_practice_drift.py:518-523`); it is allowlisted, so P2b is silent |
| The `ask_codex.sh` default names a retired id, no row does | P2c DRIFT | `elif d not in codex_rows` (`:549`); covered by the self-test case `p2c_codex` |
| Default **and** a row name the same retired id | **passes** | both conditions above |
| A recent devlog header names a retired id | passes, as it must | the id is on the by-design line, so it is in `declared_for_use` (`:527`) |

The register row says a default alone passes as well; the second line of the table corrects that.

The line today: `gpt-6.2-astra`, `gpt-6.2-sol`, `gpt-6-astra`, `gpt-6.1-sol`, `gpt-5.6-terra`,
`gpt-5.6-luna`, `gpt-5.6-sol`. Only `gpt-6.2-sol` is an escape hatch. The other six were replaced on
2026-11-15 (b81b309), 2026-11-30 (2a070f9) and 2026-12-12 (9684740), and the header of `ask_codex.sh`
(`:12-17`) already describes them that way.

**Bottom line:** the document tells two kinds of exception apart in prose, and the checker reads only
structure.

## 2. Mechanism

Protocol §9.1 gets a second line directly below the first:

```markdown
**Allowlisted but named by no row (by design):** `gpt-6.2-sol`

**Retired, allowlisted only to reproduce an earlier round:** `gpt-6.2-astra`, `gpt-6-astra`, `gpt-6.1-sol`, `gpt-5.6-terra`, `gpt-5.6-luna`, `gpt-5.6-sol`
```

Checker:

- **One strict reader for both anchored lines.** The line must be unfenced, hold nothing after the
  anchor but a comma-separated list of back-ticked ids (or nothing), and be followed by a blank line.
  Anything else is an `ExtractionError`: a wrapped or malformed line must not read as a shorter list.
  Both lines must occur exactly once, outside any fence, closed or not. Not in
  `guard_required`: an empty line is valid. A line that was emptied by mistake cannot be told from an
  intended empty one; that limit stays.
- `declared_for_use = declared | retired | grok allowlist`. `declared` keeps its formula.
- **New probe P2f, DRIFT:** a retired id named by a depth row (either column), by the by-design line, or
  by the Grok policy (the latest allowlisted grok). One finding per id, listing every place. A Grok-column
  id that P2c already reported is not listed a second time. A P2c about the *default* suppresses
  nothing: it is a different place to repair.
- P2b's by-design loop also covers the retired line: that line says "allowlisted" too.
- P2d becomes `allow - declared - retired - reported`.

| Planted | Findings |
|---|---|
| retired id in a Codex row | P2f |
| in a Codex row and the default | P2f |
| default only | P2c |
| default, and also on the by-design line | P2c and P2f |
| a retired `gpt-` id in the Grok column | P2b (wrong seat) and P2f |
| an older grok, retired, in the Grok column | P2c |
| the latest grok on the retired line | P2f |
| in a devlog header | none |
| on the retired line, rejected by the wrapper | P2b |

Rejected: a list of retired ids in the checker (a second place to maintain); ordering by version
number, as for Grok (Codex names carry several families, and `gpt-6-luna` is current while
`gpt-6-astra` is not).

## 3. Steps

R1–R4 are one commit: the fixtures fail without the anchor that R1 requires, and the live run fails
without R4.

- [x] **R1** Checker: anchors, the strict reader, P2f, the P2a/P2b/P2d changes, module docstring.
- [x] **R2** Self-test: `_PROTO` gets an empty retired line by default (the clean fixture uses
  `gpt-5.6-terra` as a live model, so production ids cannot go there); one case per row of the table
  above; line missing, twice, fenced, malformed, wrapped; a live hatch named by a row stays silent.
- [x] **R3** Mutation suite: anchor `D-c22` (the exact `declared_for_use` line) updated; one mutant per
  new behaviour.
- [x] **R4** Protocol §9.1: the two lines; the paragraph after them rewritten to the table of §1 (its
  "excused everywhere" was already wrong for a default).
- [x] **R5** The DR-205 row: it calls `gpt-6.1-sol` the hatch, lists three of the six retired ids, and
  says a default alone passes. Corrected when the row is closed.

## 4. Gate

- `--self-test` passes; the mutation suite kills every mutant with no BROKEN anchor (73/73 before).
- The live run reports the findings of 2026-12-12 and no other: four P3, P2d for `gpt-5.4`,
  `gpt-5.4-mini`, `gpt-5.5`, `grok-4.5`, `grok-4.6`, P1b, P4.
- `gpt-5.6-terra` planted in a Codex row of a copy of the tree: the **P2f line** appears; under the old
  checker no P2 DRIFT appears. `--strict` exit 1 is no evidence, because the four P3 already cause it.

## 5. Open Questions

- **O1** `cross_review.sh --quick` pins its own models, and no probe reads that pin; a retired id there
  would pass. Same class of gap, different extractor. Proposal: leave it out; the depth table's
  `--quick` row names the same models, and a reader compares the two.

## 6. Audit Trail

- `tmp/ai_exchange/review_practice_drift_retired_ids.md`

  round 1, 2026-12-12 (Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high): all findings confirmed in
  source. Folded in: strict reader (Codex 1, Grok "one physical line"), no suppression of a second
  place (Codex 2), register row (both), P2d formula, fixture collision, one commit, non-discriminating
  exit code, expected overlaps (Grok). The three commit ids were checked with `git log -S`.
