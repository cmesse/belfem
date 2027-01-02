# Text after a number in the input file is an error

**Date:** 2027-01-02
**Purpose:** `90deg`, `2,5 mum` and `1e-6x` stop with a message instead of being read as 90 rad, 2 mum and 1e-6
**Module:** core, io, fem/maxwell
**AIs involved:** Claude Opus 5.6 ( change, tests ); plan and code jury: Fable, gpt-6.3-astra high, grok-4.7 high; comment and prose sweeps gpt-6-luna medium
**Status:** done; plan `todo/closed/input_numbers_with_trailing_text.md`
**Verification:** all suites in Release/Blaze and Debug/Armadillo ( cache checked ), MPI on 2 and 4 ranks; all 21 example decks, short runs on 4 ranks in Release/Blaze, no refusal
**Exchange:** `review_input_numbers`

## Summary

`to_real` used `strtod` and ignored what followed the number. `phase : 90deg` became 90 without a unit, which is radians; a tape layer of `2,5 mum` became
2 mum thick; `W/m^2/K` was read as W/m^2. `to_real` now returns NaN unless the whole string is one number, surrounding spaces aside.

- `Section::create_key` passes only the first word and first erases the numbers of an earlier value of the same key. Otherwise `RRR : 50 ; RRR : 2,5 ;` would give 50.
- A bad number stops the run when it is read as a number, not while the deck is parsed. File names and lists of IDs such as `2D_tape.msh` and `1,2,3` stay readable as text.
- The message names section, key and value. Deck text is now an argument of `%s`; before, it was used as the format string.
- The mesh tag writes malformed words as text. Otherwise `1-2` and `1e` would both be `nan` in the tag.

## Evidence

The new tests for the number, the unit exponent, the section and the layer fail on the old code. The mesh tag tests pass on both; they guard the repair.
Fable compiled the old and the new reader and compared 21 decks: all strings and all mesh tags are identical, 16 keys lose a number that nobody reads.

`pancake` first stopped in the deck run because the sandbox had neither its mesh nor its material file. With both in place it finished two steps.

## What the jury changed

Plan: reader and `create_key` are one change, the unit exponent, the repeated key, the empty value. Code: an embedded NUL, `nan` as second word, a tag test
that a wrong repair would have passed. All three approved with changes; the last corrections were not re-read by an auditor.

## Left as it is

An angle without a unit stays in radians. A missing semicolon drops a line without a message. `1 2,0,0` is read as 12, 0, 0, because lists lose their
spaces. `RRR : 50 mm` is converted and not refused. `std::stoi` in intersection and curve IDs and the XML and CSV readers were not changed.
