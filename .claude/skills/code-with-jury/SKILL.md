---
name: code-with-jury
description: BELFEM's standing loop for any change to executable code beyond a trivial fix — plan, plan jury (Codex + Grok), implement, code jury, close out. Load it before writing a plan or touching a source file in src/, tests/ or nonfree/, including a one-line fix to a factory, kernel, solver or IWG, and whenever the user says "plan+audit->code+audit", "jury", "audit this", or asks for a fix, refactor or new feature in C++/Fortran/CMake. Also names what is exempt (comments, docs, registers, diagnostic probes) so the round is not spent where it buys nothing.
---

# plan+audit → code+audit

Christian's standing rule: **every** code change beyond a trivial fix runs the full loop, and
every audit launches **both** Codex and Grok. Three vendors exist to cover each other's blind
spots — a second blind Claude shares Claude's training and is not a substitute.

The round mechanics are frozen elsewhere and are not restated here:
`.claude/commands/cross-review.md` (one round, step by step) and
`doc/ai_collaboration_protocol.md` §9–§11 (depth table, evidence ladder, stop condition).
This skill is the **outer loop** those rounds sit inside.

## Is the round owed?

| Change | Round owed? |
|---|---|
| Anything that compiles into the binary — C++, Fortran, CMake logic | **yes**, even one line |
| Comment text, Doxygen, `doc/*.md`, `todo/`, `devlog/`, debt register | no — lands on approval. User-facing docs still take the Codex **language sweep** (CLAUDE.md) |
| Diagnostic probe: temporary print, counter, dump | no — land it, strip it when its question is answered. Piggyback it on a fix's round when both are in flight |
| Tooling script under `scripts/` or `.claude/scripts/` (Python, shell) | **yes** — Christian's ruling 2026-09-22. It does not compile into the binary, but a checker that reports "38/38 hold" is acted on as evidence, so a false negative is the harmful kind of wrong. Round-1 depth, not the astra row |
| Input deck, `.geo`, example data | no, unless it changes a key's contract — then also `doc/input_file_reference.md` **and** `doc/input_schema.yaml` |

A task that mixes text and code **splits**: land the text, route the code through the jury.

## The loop

Two stops. Everything else runs unattended.

### 1 — Plan

Write the plan as a `todo/<topic>.md` file per `todo/plan_template.md` (Dn/Rn/On step IDs, gap
table, live checkboxes, Status line), or inline for a small fix. It must name: the defect or
goal, the files and functions touched, the mechanism of the fix, what could break, and the
**gate** that will decide it (a reproducer, `make check-fast`, a probe — name it now, not later).

### 2 — Plan jury

Pick the slug `review_<topic>`, pre-register your own complete findings on the plan to
`tmp/ai_exchange/<slug>.md`, then dispatch on the plan file's path. Follow
`.claude/commands/cross-review.md` from its step 2 — pre-registration before dispatch is the
protocol, not a formality. No entry of yours on disk, no dispatch, in the code round as well; to keep the seats
blind, put it into `<slug>_claude.md` and not into the auditors' file (`INC-617`).

**Settle your own doubts first** (`L-24`; plan round and code round alike). Search your entry for "not
traced", "I assume", "I know no other", "should agree", "not tried". For each one open the callee, the
writer of the variable or the old file, or run it, and write down what you found. Only a doubt that needs
Christian or a long run may be dispatched open. Two of the P0 of December 2026 stood in the
pre-registration as remarks.

For a plan, also answer in the plan itself: does the failing case reach the line to be changed (one verbose
run)? What else does a stop that is being lifted catch? Which files written before the change (`.bfm`,
dump) will meet the new code?

### 3 — ⛔ STOP: plan approved, edits approved

Report the reconciled plan findings and the P0/P1 list. Ask for approval of the plan **and** for
permission to edit source — the session is read-only by default. Do not implement before both.

### 4 — Implement

Apply the plan as approved. Write comments last and keep them short (`doc/commenting_guidelines.md` §4:
three lines unless they contain a citation, contract or table; tests get one line). Before the commit, every added comment goes through a Codex prose sweep (luna,
medium), also in scripts and tests; check each edit against the code. Jury findings, rounds and reviewer names go in the devlog, never into a source comment. Keep the diff to the plan's scope; a discovery that widens it comes
back here as a plan amendment, not as extra hunks. Syntax-gate what you write
(`-fsyntax-only` with `-std=gnu++17` and the real warning flags — below the compile rung, say so),
and never call it verified on that basis.

**Before the diff goes to the jury**, where they apply:

- **Plan against diff.** Go through the plan step by step; a step left out or changed is named in the
  entry. Check that the diff does not use something the plan ruled out.
- **Guards, both directions** (`L-16`). List the legal states the guard must accept and the bad states it
  must stop, each with its route: fresh build, cache, named `.bfm`, dump, other deck, rank without
  elements. "Nothing seen" is not "condition met". NaN is tested by name, never used as "not set". A refusal
  on rank 0 alone leaves the others at the next collective, in tests too (`INC-605`).
- **The state after a failure** (`L-18`). Follow the failing return into its caller and to the end: what is
  kept, what is deleted, what does the user read? A rollback is compared member by member with
  everything an attempt changes.
- **Take each fix out once.** A test must go red, for the latest repair as well as for the original
  change. Look at the fixture too: is the conductor coupled, does the event occur, is the input there? Does
  the helper call the function as the executable does? The reference value comes from a closed form or an
  independent method, never from the function under test (`INC-602`, `INC-615`).
- **All tests that call the changed function**, found by a search, not by the names in the diff.
- **A tolerance or guard is numerics too.** Write down the formula it is meant to test, its reference
  scale, and where it rounds or divides; then check that the code computes that formula (a quadrature
  weight stands outside the square, a scaling factor inside). Ask what the scale hides: a scale over
  the whole field suits a Newton residual and hides a small element in a claim made per element. Put
  tiny, huge and one-small-element inputs into the tests; Christian runs them.
- **Methods that must agree.** If two methods describe the same object (a value and its derivative, a
  fast and a reference path) and the base class does not compute one from the other, a class that
  overrides only one describes two objects. Override both, unless the base documents its fallback as
  valid (`JcFunction::deval_dB` returns 0, "no field channel"). Test with a subclass whose difference
  is small but well above the test's tolerance.
- **A test pins the property, not the path.** Assert the result, up to any freedom the problem leaves
  (gauge, sign, order), on an input where the wrong version gives another result. Assert the path
  where it is the contract: the fallback ran, the cap holds, the cache was used. A wrong Jacobian or
  preconditioner can still converge to the right answer: compare the Jacobian with an independent
  derivative, and where speed is part of the contract bound the iterations from above.

**What a check proves** (tests, gates, measurements and scripts alike):

- **It counts what it looked at.** "All hold" over an empty set is no result; a test run states how many tests ran.
- **A gate runs twice before it counts:** on a wrong case, where it must fail, and on a right one, where it must pass.
  Read the message of the failure: a build error, an old binary or an earlier guard is not a catch.
- **The sample holds the case that decides.** Name the rare case and show that it is in it. Give the result per row or
  file beside every total, mean or maximum.
- **Count which path gave the result.** A fallback hides that the new path failed.
- **The reference takes the same test.** If it fails too, the result says nothing about the subject until the cause is found.
- **Start a tool once as its user does,** outside the test runner.
- **Advice in an error message is code.** Walk through what happens when it is followed.

### 5 — Code jury

**Shared checkout:** `git diff HEAD -- <your files> > tmp/ai_exchange/<slug>.diff` and dispatch
on that path. The default `git diff HEAD` would hand the auditors every peer's half-finished
edit as your own. Pre-register that the diff is own-files-only. `git diff HEAD` leaves out untracked
files: append each new source, test, `.geo` and `.msh`, or name it with its path in the brief. Compare the
`??` lines of `git status --short` with the diff before dispatch; the rule alone failed twice. When a diff
gets long, split the brief by invariant, not by file.

Same slug as the plan round, so the plan and code entries sit in one thread. Then the mandatory
verification pass: re-check **every** auditor `file:line` against source, label
CONFIRMED / REFUTED / UNVERIFIABLE with the evidence quoted, and append the reconciliation table.

Your own table is evidence for the next round, so it gets the same care: numbers come from the log, not
from the thread, with unit and what one line counts. Every finding has a line with a disposition; "info" is
not one. Count the points of each report, its table of missing tests included, and count your lines; the
numbers go under the table (`L-26`). The code round starts from the plan round's table. A remedy the
auditors agree on is still a hypothesis: name the case that would break it and test it (`INC-596`). An "approve" covers what the auditor says it looked at and nothing more.

`git status` after any Grok round — Grok has edited source during a read-only audit before.

### 6 — ⛔ STOP: fixes are a separate approved step

Report the reconciliation. Never apply a finding inside the round that raised it. Then hand
Christian the gate to run — **he runs builds and binaries**, not you.

**Can the case occur at all?** Before a repair is proposed, name the caller and the state that produce it under BELFEM's
contracts, and say what a normal release run does. If there is none, the finding gets a sentence in the record and no
repair; hardening is Christian's choice and is called that. After a ruling, look for the evidence it makes void, not
only for the old sentence.

**Repair the class, not the case** (`L-25`). Before editing write: the finding is an instance of …, its
members are …. Repair the list, with a test per repair. One in six errors of December 2026 came from an
earlier fix. When a second round finds a gap in the same guard, record or rollback, stop patching: say
which design choice produces the cases and take that to Christian. Record it in the plan as "second gap in …",
also when the answer is a new design. A repair that no auditor has re-read is
reported as "not re-read", in the summary to Christian and in the devlog.

### 7 — Close out (same session)

Devlog `devlog/dlYYYYMMDD_topic.md` + `devlog/README.md`. Tick the plan's checkboxes and refresh
its Status line. An item opened or closed also updates `devlog/campaigns/<name>.md` **and**
`todo/debt_register.md` in this session — register rows are exactly 6 cells, rebuilt cell by cell.
Work scoped to `nonfree/` logs to `nonfree/devlog/` and suppresses the exchange tier entirely:
no exchange file, no jury, coordination in chat.

## Depth

`doc/ai_collaboration_protocol.md` §9.1 owns the table and `.claude/commands/cross-review.md`
carries the operational excerpt — read one of those rather than a third copy. Set all four
variables explicitly; `cross_review.sh --jury` refuses without them, so a round's depth is always
in the record.

The row this loop reaches for most often: **critical framework code** — `src/mesh`,
`src/fem/kernel`, dof manager, sidesets, blocks, calculator, basis, distributor, `src/fem/maxwell`
factories — puts `gpt-6.3-astra` on the Codex seat for the plan audit and the code audit alike.
Name the model in the exchange entry either way.

## When a voice is missing

If either vendor's quota or budget runs out, **say so immediately** and let Christian decide — he
can top up credits. Do not silently proceed on two voices, and do not substitute a blind Claude.
Note the missing voice in the exchange file with the reduced-independence caveat.

## Hard limits

- **Cohomology core is closed to AI edits** — `cl_Cohomology`, `cl_Homology`,
  `cl_SimplicialComplex`, `cl_Chain`, `cl_Cochain`, `fn_Smith`. Session edit approval does not
  lift it. Read, report to Gregory.
- **Physics and design questions are never settled by vote.** Route them to Christian and the
  literature. Two auditors agreeing is the weakest rung of the evidence ladder and never lifts a
  verdict past source-trace.
- **Say "reviewed", not "verified"**, until an executable gate has actually run.
- **Stop condition:** no further round on the same subject without a material code change, new
  experimental evidence, reviewer disagreement on a load-bearing point, or a safety boundary.
  Otherwise the next step is the gate.
