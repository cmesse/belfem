# Comment sweep 3: large blocks in the C++ sources

**Date:** 2026-12-14
**Purpose:** Christian: check comment blocks of more than five lines against `doc/commenting_guidelines.md` and clean the likely AI-written ones with Sol.
**Module:** `src/`, `tests/`, `examples/` (comments only)
**AIs involved:** Codex `gpt-6.2-sol`/medium (proposals, two passes); Claude Opus 5.5 (selection, every old/new pair read, 81 overrides, gates). No second auditor read the result.
**Status:** COMPLETE. Committed in three commits.
**Verification:** `check_comment_only.sh` OK on 271 files. Independent control: GCC with comments removed gives the same token text before and after for all 271 files. `check_comments.py` 0 blocks, 245 length warnings. `check_citations.py` all resolve. No build was run.

## Result

- 702 blocks (7953 lines) selected: blocks last changed since September 2025, without banners, licenses and the closed cohomology core.
- 651 rewritten or deleted, in 271 files: 7698 lines out, 2602 lines in.
- First commit, 116 files: statements the code contradicts. Second commit: shortening only.
- The statements in a correction were compared with the cited lines for most entries, not for all.

## Citations

A per-block comparison found three citations the sweep had dropped (Messe et al. 2023 §2.7 and a DOI in `powerlaws.hpp`, the two nitrogen transport correlations in the VDI test). Restored. `check_citations.py` could not see this: it checks what is present. Christian: never strip citations; now a sweep rule in `doc/commenting_guidelines.md` §13.

## Left out

- The closed cohomology core, comments included.
- 99 blocks in the files of the running timestep work: `cl_FEM_Controller.{cpp,hpp}`, `cl_IWG_Timestep.hpp`, `fn_FEM_timestep_control.hpp` and their tests.
  Done later the same day, after the timestep commit `89877c4`, in `f1838ed`: 97 shortened, 2 deleted, in `cl_FEM_Controller.{cpp,hpp}` and `cl_IWG_Timestep.{cpp,hpp}`. Comment-only check OK, citations compared per block; not built. F13 and F14 were found there.
- `check_comments.py` still gives 245 length warnings in the changed files. Those kept on purpose are contracts, formulas or tables; blocks outside the selection were not judged.

## Defects found

Twelve, none changed: `todo/code_findings_from_comment_sweep_3.md`. F1 and F2 concern user material callbacks for `mu(H,T)`, `lambda(T,B,angle)` and `rho(T,B,angle)`, which do not work.
