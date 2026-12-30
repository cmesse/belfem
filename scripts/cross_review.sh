#!/usr/bin/env bash
# cross_review.sh — auditor-dispatch driver for the frozen three-AI review protocol
# (doc/ai_collaboration_protocol.md). This script only talks to the auditors;
# pre-registration, citation verification, and the reconciliation table are the
# caller's (Claude's) job — see .claude/commands/cross-review.md.
#
# Usage:
#   cross_review.sh [--jury]  [path]     parallel, blind Codex + Grok audits (default)
#   cross_review.sh --relay   [path]     sequential; each auditor sees the thread so far
#   cross_review.sh --quick   <commit>   one auditor (commit-hash parity), for the post-commit hook
#
# Target: no path -> `git diff HEAD` (clean tree -> last commit); path -> that file.
# Output in the exchange directory: $AI_EXCHANGE_SLUG.md; for --quick autoreview.md, and
# AUTOREVIEW_P0.flag on P0/CRITICAL findings.
# Env: AI_EXCHANGE_SLUG (exchange topic, default "scratch"), DIFF_CAP (default 400 lines).
# Depth: --jury/--relay REQUIRE an explicit CODEX_MODEL, CODEX_EFFORT, GROK_MODEL and GROK_EFFORT
# (see the depth-selection table in doc/ai_collaboration_protocol.md); --quick pins its own cheap
# tier and forces it onto the auditors, so the unattended hook cannot be retuned by an exported
# value in whatever shell happened to commit.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# pin the toolchain before anything runs — hook invocations have a bare environment
. "$ROOT/scripts/scls_env.sh"
SCRIPTS="$ROOT/.claude/scripts"
EXDIR="$ROOT/tmp/ai_exchange"
DIFF_CAP="${DIFF_CAP:-400}"
mkdir -p "$EXDIR"

MODE="jury"
case "${1:-}" in
    --jury)  shift ;;
    --relay) MODE="relay"; shift ;;
    --quick) MODE="quick"; shift ;;
    --*)     echo "cross_review.sh: unknown flag $1" >&2; exit 1 ;;
esac
TARGET="${1:-}"
# Canonicalized exactly as the wrappers do (ask_codex.sh sanitize_slug), so the receipt paths and
# the final exchange file built from SLUG here are the files the wrappers actually write.
SLUG="$(printf '%s' "${AI_EXCHANGE_SLUG:-scratch}" | tr 'A-Z' 'a-z' | tr -c 'a-z0-9_' '_' | sed 's/_\{2,\}/_/g; s/^_//; s/_$//')"
[ -n "$SLUG" ] || SLUG="scratch"

# --- Depth selection ---------------------------------------------------------
# Resolved before the subject is built so a missing depth costs no git work and no
# vendor call. Note the ${VAR:-} guards: this script runs under `set -u`, so a bare
# expansion of an unset name would abort with "unbound variable" instead of the
# message that tells the caller what to do.
if [ "$MODE" = "quick" ]; then
    # Unattended, per-commit, and paid for on every commit — the cheap rung, pinned here
    # rather than left to the wrapper defaults, which are tuned for interactive audits.
    CODEX_MODEL="gpt-6-luna"; CODEX_EFFORT="medium"
    GROK_MODEL="grok-4.7";      GROK_EFFORT="medium"
else
    MISSING=""
    for V in CODEX_MODEL CODEX_EFFORT GROK_MODEL GROK_EFFORT; do
        [ -n "${!V:-}" ] || MISSING="$MISSING $V"
    done
    if [ -n "$MISSING" ]; then
        echo "cross_review.sh: --$MODE needs an explicit depth. Unset:$MISSING" >&2
        echo "A jury round without a recorded depth cannot be compared to any other round." >&2
        echo "Pick a row from the depth-selection table in doc/ai_collaboration_protocol.md, e.g." >&2
        echo "  CODEX_MODEL=gpt-6.1-terra CODEX_EFFORT=high GROK_MODEL=grok-4.7 GROK_EFFORT=high \\" >&2
        echo "  AI_EXCHANGE_SLUG=$SLUG scripts/cross_review.sh --$MODE${TARGET:+ $TARGET}" >&2
        exit 1
    fi

    # Presence is not enough. The wrappers reject a bad value, but they reject it one leg
    # at a time: a typo would fail the Codex leg, let the Grok leg run and bill, and leave
    # the round exiting 0 with a synthetic "Audit FAILED" entry that reads like a vendor
    # outage. Refuse the whole round here instead, before anything is dispatched.
    case "$CODEX_MODEL" in
        gpt-6.3-astra|gpt-6.2-astra|gpt-6.2-sol|gpt-6.1-terra|gpt-6-luna|gpt-6-astra|gpt-6.1-sol|gpt-5.6-sol|gpt-5.6-terra|gpt-5.6-luna|gpt-5.5|gpt-5.4|gpt-5.4-mini) ;;
        *) echo "cross_review.sh: bad CODEX_MODEL '$CODEX_MODEL' (see the depth table)" >&2; exit 1 ;;
    esac
    case "$GROK_MODEL" in
        grok-4.7|grok-4.6|grok-4.5) ;;
        *) echo "cross_review.sh: bad GROK_MODEL '$GROK_MODEL' (see the depth table)" >&2; exit 1 ;;
    esac
    for V in CODEX_EFFORT GROK_EFFORT; do
        case "${!V}" in
            low|medium|high|xhigh) ;;
            *) echo "cross_review.sh: bad $V '${!V}' — allowed: low medium high xhigh" >&2; exit 1 ;;
        esac
    done
fi

timestamp() { date '+%Y-%m-%d %H:%M:%S %Z'; }

# Truncate stdin at DIFF_CAP lines with an explicit marker ($1 = label).
cap_lines() {
    awk -v cap="$DIFF_CAP" -v label="$1" \
        'NR <= cap { print } END { if ( NR > cap )
             printf "\n[%s truncated at %d of %d lines — read the listed files in the repository yourself for the rest]\n", label, cap, NR }'
}

# One private directory per round, so concurrent rounds never share a path. The template must
# end in X's: BSD mktemp randomizes only trailing X's, and GNU mktemp may reject anything else.
# The trap goes in only once the directory exists, and also releases the merge lock if this
# round dies holding it. RUNTAG, the random suffix, makes the per-seat receipt names below unique
# to this round; it is lowercased because the wrappers lowercase the slug they write to, and on a
# case-sensitive filesystem a mixed-case receipt path would miss the file.
WORKDIR="$(mktemp -d "${TMPDIR:-/tmp}/cross_review.XXXXXX")"
LOCKDIR=""
trap 'rm -rf "$WORKDIR"; [ -z "$LOCKDIR" ] || rmdir "$LOCKDIR" 2>/dev/null || true' EXIT

# mkdir is atomic on a local disk; flock(1) is missing on stock macOS.
# Returns 1 after 120 s. Not in a subshell: the exit trap needs LOCKDIR to release the lock.
take_lock() {  # $1 = exchange slug
    local tTries=0
    until mkdir "$EXDIR/.$1.lock" 2>/dev/null; do
        tTries=$(( tTries + 1 ))
        [ "$tTries" -lt 120 ] || return 1
        sleep 1
    done
    LOCKDIR="$EXDIR/.$1.lock"
}
drop_lock() { rmdir "$LOCKDIR"; LOCKDIR=""; }

SUBJECT_FILE="$WORKDIR/subject.md"
PROMPT_FILE="$WORKDIR/prompt.md"
RUNTAG="$(printf '%s' "${WORKDIR##*.}" | tr 'A-Z' 'a-z')"

# --- Resolve the review subject --------------------------------------------
if [ "$MODE" = "quick" ]; then
    [ -n "$TARGET" ] || { echo "cross_review.sh: --quick needs a commit" >&2; exit 1; }
    # Never review mid-rebase; skip merge commits (noisy diffs).
    GITDIR="$(git -C "$ROOT" rev-parse --absolute-git-dir)"
    { [ -d "$GITDIR/rebase-merge" ] || [ -d "$GITDIR/rebase-apply" ]; } && exit 0
    SHA="$(git -C "$ROOT" rev-parse --verify "$TARGET^{commit}")"
    git -C "$ROOT" rev-parse -q --verify "$SHA^2" >/dev/null && exit 0
    DESC="commit ${SHA:0:12}"
    { git -C "$ROOT" show --no-color "$SHA" | cap_lines "diff of $DESC"
      printf '\nChanged files:\n'
      git -C "$ROOT" show --name-only --format= "$SHA"
    } > "$SUBJECT_FILE"
elif [ -n "$TARGET" ]; then
    FILE="$TARGET"
    [ -f "$FILE" ] || FILE="$ROOT/$TARGET"
    [ -f "$FILE" ] || { echo "cross_review.sh: no such file: $TARGET" >&2; exit 1; }
    DESC="file $TARGET"
    cap_lines "$DESC (full file at $TARGET)" < "$FILE" > "$SUBJECT_FILE"
else
    if git -C "$ROOT" diff --quiet HEAD -- ; then
        SHA="$(git -C "$ROOT" rev-parse HEAD)"
        DESC="last commit ${SHA:0:12} (working tree clean)"
        { git -C "$ROOT" show --no-color "$SHA" | cap_lines "diff of $DESC"
          printf '\nChanged files:\n'
          git -C "$ROOT" show --name-only --format= "$SHA"
        } > "$SUBJECT_FILE"
    else
        DESC="working-tree diff vs HEAD ($(git -C "$ROOT" branch --show-current))"
        { git -C "$ROOT" diff --no-color HEAD | cap_lines "$DESC"
          printf '\nChanged files:\n'
          git -C "$ROOT" diff --name-only HEAD
        } > "$SUBJECT_FILE"
    fi
fi

# --- Priming (split by mode — jury stays minimal, blind) --------------------
PRIME_JURY="You are an independent reviewer. Cite file:line for every claim. State a confidence level (high / medium / low) per finding."
PRIME_RELAY="$PRIME_JURY Find what the prior reviewers whose findings appear in the exchange thread missed."
PRIME_QUICK="$PRIME_JURY Label every finding with a severity: P0 (must fix), P1 (should fix), or P2 (minor). Only write the token P0 when reporting an actual P0 finding; for a clean result write 'no must-fix findings' without using the severity tokens."

build_prompt() {  # $1 = priming
    { printf '%s\n\n' "$1"
      printf 'Review subject: %s.\n' "$DESC"
      printf 'Review the content below for defects, risks, and violations of doc/coding_philosophy.md. Read-only — modify nothing.\n\n'
      printf -- '--- BEGIN REVIEW SUBJECT ---\n'
      cat "$SUBJECT_FILE"
      printf -- '--- END REVIEW SUBJECT ---\n'
    } > "$PROMPT_FILE"
}

run_auditor() {  # $1 = codex|grok, $2 = exchange slug
    # Prefix assignment, not plain assignment: the values resolved above are shell variables,
    # not exported ones, so without this the wrappers would fall back to their own defaults and
    # --quick would quietly keep running at the interactive tier. Prefix form also beats an
    # exported value inherited from the committing shell.
    AI_EXCHANGE_SLUG="$2" \
    CODEX_MODEL="$CODEX_MODEL" \
    CODEX_EFFORT="$CODEX_EFFORT" \
    GROK_MODEL="$GROK_MODEL" \
    GROK_EFFORT="$GROK_EFFORT" \
    "$SCRIPTS/ask_$1.sh" - < "$PROMPT_FILE"
}

# cat the temp-slug exchange file into stdout, or an honest failure entry. The caller removes the
# file, and only after the text is where it belongs.
collect() {  # $1 = temp slug file, $2 = voice name, $3 = exit code
    # The failure header carries the depth too: a round that produced no audit still has to
    # say what it asked for, or the record cannot distinguish "asked shallowly" from
    # "vendor was down".
    local tModel tEffort
    case "$2" in
        CODEX) tModel="$CODEX_MODEL"; tEffort="$CODEX_EFFORT" ;;
        *)     tModel="$GROK_MODEL";  tEffort="$GROK_EFFORT"  ;;
    esac
    if [ -s "$1" ]; then cat "$1" || return 1
    else printf '\n---\n\n# %s %s  (model=%s, effort=%s)\n## Audit FAILED\nWrapper exit %s — no usable audit produced (see %s/_cross_review.log).\n' \
                "$2" "$(timestamp)" "$tModel" "$tEffort" "$3" "$EXDIR" || return 1
    fi
}

LOG="$EXDIR/_cross_review.log"
case "$MODE" in
jury)
    build_prompt "$PRIME_JURY"
    JC="$EXDIR/${SLUG}_jury_codex_${RUNTAG}.md"; JG="$EXDIR/${SLUG}_jury_grok_${RUNTAG}.md"
    rm -f "$JC" "$JG"
    run_auditor codex "${SLUG}_jury_codex_${RUNTAG}" >/dev/null 2>>"$LOG" & CPID=$!
    run_auditor grok  "${SLUG}_jury_grok_${RUNTAG}"  >/dev/null 2>>"$LOG" & GPID=$!
    CRC=0; GRC=0
    wait "$CPID" || CRC=$?
    wait "$GPID" || GRC=$?
    if ! take_lock "$SLUG"; then
        echo "cross_review.sh: could not take $EXDIR/.$SLUG.lock within 120 s; nothing appended." >&2
        echo "  The audits are kept in $JC and $JG." >&2
        echo "  If no other round on this slug is running, the lock is stale: rmdir it and append them by hand." >&2
        exit 3
    fi
    # The receipts hold the only copies of the audits until the append succeeds.
    # Not "if ! { ...; } >>": bash does not negate the status of a redirection that fails to open.
    { collect "$JC" CODEX "$CRC" && collect "$JG" GROK "$GRC"; } >> "$EXDIR/$SLUG.md" || {
        echo "cross_review.sh: could not append the audits to $EXDIR/$SLUG.md; it may hold a part of them." >&2
        echo "  The audits are kept in $JC and $JG." >&2
        echo "  Remove what was written of this round from the thread, then append both by hand." >&2
        exit 3
    }
    collect "$JC" CODEX "$CRC" || true
    collect "$JG" GROK "$GRC" || true
    rm -f "$JC" "$JG"
    drop_lock
    ;;
relay)
    build_prompt "$PRIME_RELAY"
    run_auditor codex "$SLUG" 2>>"$LOG" || echo "cross_review.sh: codex relay leg failed (continuing)" >&2
    run_auditor grok  "$SLUG" 2>>"$LOG" || echo "cross_review.sh: grok relay leg failed" >&2
    ;;
quick)
    build_prompt "$PRIME_QUICK"
    case "${SHA: -1}" in
        [02468ace]) AUDITOR=codex ;;
        *)          AUDITOR=grok  ;;
    esac
    QSLUG="autoreview_${SHA:0:12}_${RUNTAG}"
    QT="$EXDIR/$QSLUG.md"
    rm -f "$QT"
    QRC=0
    run_auditor "$AUDITOR" "$QSLUG" >/dev/null 2>>"$LOG" || QRC=$?
    TS="$(timestamp)"
    P0LINE=""
    if [ -s "$QT" ]; then
        # negation filter: "No P0/P1 defect ..." must not raise the flag
        P0LINE="$(grep -E '\bP0\b|\bCRITICAL\b' "$QT" | grep -m1 -viE 'no (p0|p0/p1|critical)|without p0|zero p0' || true)"
        P0LINE="${P0LINE:0:160}"
    fi
    # The hook discards stderr, so a failure goes to the log too. The receipt stays.
    quick_failed() {
        local tMsg="cross_review.sh: $1; $DESC not merged. Once the cause is gone, remove what was written of it, then merge it by hand:
  { printf '\\n## commit $SHA\\n'; cat '$QT'; } >> '$EXDIR/autoreview.md' && rm '$QT'"
        printf '%s\n' "$tMsg" >> "$LOG" || true
        printf '%s\n' "$tMsg" >&2
        exit 3
    }
    # Before the lock, so that a stale lock cannot hide a P0.
    if [ -n "$P0LINE" ]; then
        printf '%s %s %s: %s\n' "${SHA:0:12}" "$TS" "$AUDITOR" "$P0LINE" >> "$EXDIR/AUTOREVIEW_P0.flag" ||
            quick_failed "AN UNFLAGGED P0 is in this audit: could not write AUTOREVIEW_P0.flag"
    fi
    take_lock autoreview || quick_failed "could not take $EXDIR/.autoreview.lock within 120 s (if no review is running it is stale: rmdir it)"
    { printf '\n## commit %s %s auditor=%s\n' "$SHA" "$TS" "$AUDITOR" &&
      collect "$QT" "$(printf '%s' "$AUDITOR" | tr '[:lower:]' '[:upper:]')" "$QRC"
    } >> "$EXDIR/autoreview.md" || quick_failed "could not append to autoreview.md"
    rm -f "$QT"
    drop_lock
    ;;
esac
echo "cross_review.sh: done ($MODE, $DESC; codex=$CODEX_MODEL/$CODEX_EFFORT grok=$GROK_MODEL/$GROK_EFFORT)" >&2
