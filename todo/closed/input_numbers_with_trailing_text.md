# The input reader ignores text after a number

**Date:** 2027-01-01
**Purpose:** `90deg`, `2,5 mum` and `1e-6x` stop with a message instead of being read as 90 rad, 2 mum and 1e-6
**Module:** core, io, fem/maxwell
**Status:** DONE 2027-01-02. All suites in both builds, MPI on 2 and 4 ranks; all 21 example decks run on 4 ranks without a refusal. The mesh tag before and after was compared in a model of the reader, not in BELFEM runs.

## Defects

- [x] **D1 ( HIGH, read )** `to_real` ( `stringtools.cpp` ) uses `strtod` and ignores what follows the number. `Section::create_key` splits value and unit at the
  space. `phase : 90deg` is one word, so it is stored as the number 90 without a unit, and an angle without a unit is read in radians. With a unit that has a dimension
  ( `1T` ) the unit check stops the run, but with a message about the unit. Keys read with `get_real` and `get_int` ( tolerances, `RRR`, `n`, iterations ) ignore the rest.
- [x] **D2 ( HIGH, read )** A decimal comma is cut off: `RRR : 2,5` is 2. The thickness of a tape layer goes through the same function ( `MaxwellFactory`, and the
  mesh tag in `fn_mesh_config_tag.hpp` ), so a layer of `2,5 mum` becomes 2 mum thick.
- [x] **D3 ( MEDIUM, read )** `Section::error_key_not_real` ends in a comma operator and returns only the value, which `BELFEM_ERROR` then uses as a format string. The lookup
  in it does not lower the case of the key, so `RRR` stops in the map instead.

- [x] **D4 ( MEDIUM, Astra and Fable )** The exponent of a unit has the same cut-off: `W/m^2/K` is read as W/m^2, `A/m^2junk` as A/m^2.
- [x] **D5 ( MEDIUM, Astra )** If a key is given twice, the later value wins, but a number of the first one survives when the second is no number. `RRR : 50 ; RRR : 2,5 ;` would give 50 after
  the repair, without a message.

No shipped deck stops or changes its mesh tag: Fable applied the old and the new rule to all 2613 keys and 160 layer lines of 22 decks ( 21 examples and one draft of an extension ) in a model
of the reader. 16 keys lose a number that nobody reads: lists of IDs and the file name `2D_tapestack.msh`.

## Steps

R2 and R3 are one change; either alone breaks every value with a unit.

- [x] **R1** Tests first. `to_real`: whole word, surrounding spaces, `3.5Alpha`, `2,5`, `1e-3`, `1e`, `inf`, `nan`. `unit_to_si`: `W/m^2/K`, `A/m^2junk`. `Section`: `90deg`, `90 deg`, `2,5`, `1e-6x`, `1,2,3`,
  `2D_tape.msh`, `-196 C`, a second word such as `3 2D`, an empty value, a flag, a mixed-case key, a value with `%`, a key given twice, `direction : 1x, 0, 0`. A deck with a layer of `2,5 mum`. The mesh tag of
  two different malformed labels stays different.
- [x] **R2** `to_real` returns NaN if anything but spaces follows the number. This also repairs D4, vectors ( `get_reals` ) and the layers. The test `ToRealStopsAtTrailingGarbage`, the comment in
  `stringtools.hpp` and `src/core/doc/core_usage_guide.md` state the old behavior and are turned around.
- [x] **R3** `create_key`: the first word goes to `to_real`, if there is one; the numbers of an earlier value of the key are erased first. A second word that starts like a number is not taken as a unit, as today; new is that this
  includes `nan`, so `3 nan` stops when the key is read as a number and not while the deck is read.
  `1,2,3` and `2D_tape.msh` are no longer stored as numbers and stay readable as string or list. `get_real`, `get_int` and `get_value` stop when such a key is used as a number.
- [x] **R4** `error_key_not_real` names key, section and value and adds: a unit needs a space before it, and the decimal sign is a point. The lookup lowers the case. The message goes to `BELFEM_ERROR` as an
  argument of `%s`, also at the four sibling sites in `cl_Input_Section.cpp`, because text from the deck may contain `%`.
- [x] **R5** `fn_mesh_config_tag.hpp`: a word that looks numeric and is no number is written as text. Otherwise `1e` and `1-2` would both become `nan` in the tag. The layer thickness needs no change; the present
  check stops for NaN and prints the word from the deck.
- [x] **R6** `doc/input_file_reference.md` ( the note on the space ) and `doc/input_schema.yaml` ( `whitespace_pitfall` ). Code jury, sweeps, all suites in both builds with MPI on 2 and 4 ranks, setup of all shipped
  decks with the tag before and after.

## Not part of it

- `90deg` is not accepted as a spelling. That would need a rule for every value such as `2D` or `1e`.
- `phase : 90` without a unit stays radians ( all three auditors ).
- A statement whose semicolon is missing or stands behind a `#` is dropped without a message ( Fable ). Real, but another part of the reader.
- A dimension in a key read with `get_real` ( `RRR : 50 mm` ) is converted and not refused ( Astra ).
- Trailing text in the intersection IDs and curve keys ( `std::stoi` ), and in the readers for XML and CSV.
- A comma as decimal sign of the C library: BELFEM never sets a locale.
