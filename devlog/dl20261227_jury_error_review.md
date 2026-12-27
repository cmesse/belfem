# What the jury caught in two weeks of exchange threads

**Date:** 2026-12-27
**Purpose:** find the mistakes of Claude that Codex, Grok and Fable caught since the last revision of the `code-with-jury` skill, and turn the recurring ones into incidents, lesson cards and skill steps
**Module:** doc/lessons_learned.md, doc/lessons_learned_evidence.md, .claude/skills/code-with-jury
**Verification:** documents only. The cited passages of INC-567 to INC-599 were opened again before filing; the counts rest on the readers' ledgers.

## Method

Five readers went through the open-tree threads of 2026-12-13 to 2026-12-27, one ledger each, one row per
distinct error. A sixth read the cohomology campaign after its own error analysis of 2026-12-12 ( 222
rows ); that corpus is a separate repository and is not in the counts below. The nonfree threads were left out.
Ledgers ( local, not tracked ): `tmp/ai_exchange/error_ledger_20261227/`.

## Result

541 errors: 16 P0, 180 P1, 297 P2, 48 P3. 245 were first caught in a plan.

| Pattern | Evidence | Now in |
|---|---|---|
| The repair fits the reported case and opens the next | 87 of 541 are defects of an earlier fix; nine reports on the buffer-rim guards | new card L-25, skill step 6 |
| A doubt is written into the pre-registration and dispatched | 29 of 245 in two ledgers, two of them P0 | new card L-24, skill step 2 |
| A test or gate that cannot fail | nearest card of 72 rows | L-01, skill step 4 |
| A guard that lets the bad state through ( reload, missing evidence, NaN ) | L-16 is the nearest card of 68 rows | L-16 widened, skill step 4 |
| `.bfm` or dump written before the change | three P0 in one thread | L-02, L-12, Layer 1 |
| Failure reported, state after it wrong | autoreview flag, IV trace, energy rollback | L-18, L-19, skill step 4 |
| Numbers misread: dB, lines for solves, a table reversed | one decision of Christian had to be asked again | L-03, L-04, skill step 5 |

Most of these had a card already. The skill now asks for them at the step where they occur.

## Also corrected

- `INC-565` named two incidents: the wrapper sweep and the integer `abs` behind L-23. The second had no
  row; it is INC-567 now.

## Open

- `CLAUDE.md` and `doc/coding_philosophy.md` still say that the addenda run to INC-564, and `CLAUDE.md`
  gives Layer 1 as about 220 lines ( 244 now ). Not touched here.
- Two findings of the buffer-rim code jury have no disposition anywhere: `row()` in
  `tests/fem/support/side_coating.hpp:101` drops a NaN weight, and a shell edge with three facets gets
  no tie and no message ( the second read by two auditors, not run ).
- The new steps are procedure. Nothing checks mechanically that they are followed.
