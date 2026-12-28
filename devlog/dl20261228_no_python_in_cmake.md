# CMake no longer looks for Python

**Date:** 2026-12-28
**Purpose:** `make doc` ran a Python script; BELFEM must not depend on Python in CMake
**Module:** build system
**AIs involved:** Claude (Opus 5.6); code round: Astra (gpt-6.3-astra, medium), Grok (grok-4.7, medium), Fable
**Status:** done
**Verification:** traced configure without any Python search, with and without the nonfree modules; `make doc` in a clean copy (45 warnings, baseline 90); `check_doc_claims.py` 38/38; `update_doc_index.py --check` 0 out of date

## Summary

The only use was the `doc` target, which found Python and ran `scripts/update_doc_index.py` before
Doxygen. The step is gone. The files the script generates are tracked in git, so the build does not
need to produce them. The script is now run by hand after adding, renaming or removing a document,
and `doc/documentation_guidelines.md` lists all files it writes.

The committed navigation was out of date: the page `hts_jc_table_construction.md` was missing. It is
added here.

## What is lost

`make doc` no longer stops when a page is not filed in the navigation or an anchor is used twice.
`update_doc_index.py --check` still finds both, but no hook or nightly job calls it.

## Review

All three seats approve. Astra and Fable noted that the guidelines named only two of the four kinds
of generated content; corrected.
