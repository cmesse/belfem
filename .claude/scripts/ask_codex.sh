#!/usr/bin/env bash
# ask_codex.sh — request an independent audit from Codex and record it in the AI-only exchange.
#
# Usage:
#   ask_codex.sh "Audit this specific claim or file section..."
#   ask_codex.sh -      (reads prompt from stdin)
#   echo "prompt" | ask_codex.sh
#   AI_EXCHANGE_SLUG=periodic_thin_cut ask_codex.sh "..."   # pin the per-task topic file
#   CODEX_BIN=/path/to/codex ask_codex.sh "..."             # override the CLI location
#
# Depth selection (doc/ai_collaboration_protocol.md, "Depth Selection"):
#   CODEX_MODEL   gpt-6.3-astra|gpt-6.2-astra|gpt-6.2-sol|gpt-6.1-terra|gpt-6-luna|gpt-6-astra|gpt-6.1-sol|gpt-5.6-sol|gpt-5.6-terra|gpt-5.6-luna|gpt-5.5|gpt-5.4|gpt-5.4-mini
#                 (default gpt-6.1-terra). Only gpt-6.3-astra, gpt-6.1-terra and gpt-6-luna are named by
#                 the depth table. gpt-6.2-sol is an escape hatch, not a tier: allowlisted but
#                 deliberately unnamed, pending a measured comparison against terra. The gpt-5.6
#                 ids, gpt-6.2-astra, gpt-6-astra and gpt-6.1-sol stay allowlisted only so an earlier round can be
#                 reproduced.
#   CODEX_EFFORT  low|medium|high|xhigh (default medium)
#
#   CODEX_MODEL=gpt-6.1-terra CODEX_EFFORT=high ask_codex.sh "..."
#
# The model default is the round-1 terra model the depth table names. check_practice_drift.py
# (P2c) only checks that it is allowlisted and named somewhere in the Codex column. It is not
# read from, and need not match, ~/.codex/config.toml. The
# effort default reproduces what that config gave on 2026-08-30, before this wrapper pinned
# anything, an observation of one machine's config on one day, not a guarantee. Leaving either unset still works,
# but the entry is stamped [defaulted] and a warning goes to stderr — an unchosen tier must be
# visible in the record, because "the jury agreed" means little without knowing how hard it looked.
#
# The script prepends a role preamble so Codex knows its audit context, then appends
# the formatted response under a # CODEX header to the per-task AI-only exchange file
# ./tmp/ai_exchange/<slug>.md (audience tier: AI-only, ephemeral — see the protocol §2/§10).
# Codex's response is also echoed to stdout for Claude to read inline.

# Codex CLI resolution — must stay portable across machines and user names
# (Linux $HOME=/home/<user>, macOS $HOME=/Users/<user>):
#   1. explicit $CODEX_BIN
#   2. `codex` on $PATH
#   3. the npm global location $HOME/Applications/npm/bin/codex
if [ -n "${CODEX_BIN:-}" ]; then
    CODEX="$CODEX_BIN"
elif command -v codex >/dev/null 2>&1; then
    CODEX="$(command -v codex)"
else
    CODEX="$HOME/Applications/npm/bin/codex"
fi
if [ ! -x "$CODEX" ]; then
    echo "ask_codex.sh: Codex CLI not found or not executable: $CODEX" >&2
    echo "Install the Codex CLI, put it on \$PATH, or set CODEX_BIN=/path/to/codex." >&2
    exit 1
fi
BELFEM="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# --- Depth selection: model + reasoning effort -------------------------------
# Validated here, before the prompt is read, so a typo costs nothing: no stdin is
# consumed and no request is billed. `codex exec` has no --effort flag; effort is a
# config overlay (-c model_reasoning_effort=...), which is why the two knobs are passed
# by different mechanisms below.
CODEX_MODEL_CHOSEN=1
CODEX_EFFORT_CHOSEN=1
if [ -z "${CODEX_MODEL:-}" ]; then CODEX_MODEL="gpt-6.1-terra"; CODEX_MODEL_CHOSEN=0; fi
if [ -z "${CODEX_EFFORT:-}" ]; then CODEX_EFFORT="medium";      CODEX_EFFORT_CHOSEN=0; fi

case "$CODEX_MODEL" in
    gpt-6.3-astra|gpt-6.2-astra|gpt-6.2-sol|gpt-6.1-terra|gpt-6-luna|gpt-6-astra|gpt-6.1-sol|gpt-5.6-sol|gpt-5.6-terra|gpt-5.6-luna|gpt-5.5|gpt-5.4|gpt-5.4-mini) ;;
    *)
        echo "ask_codex.sh: unknown CODEX_MODEL '$CODEX_MODEL'" >&2
        echo "Allowed: gpt-6.3-astra gpt-6.2-astra gpt-6.2-sol gpt-6.1-terra gpt-6-luna gpt-6-astra gpt-6.1-sol gpt-5.6-sol gpt-5.6-terra gpt-5.6-luna gpt-5.5 gpt-5.4 gpt-5.4-mini" >&2
        exit 1
        ;;
esac

# Capped at xhigh on purpose: `max` buys no demonstrated accuracy here, and `ultra`
# delegates to subagents, which is a different execution shape than the single-agent
# read-only audit this wrapper is built around.
case "$CODEX_EFFORT" in
    low|medium|high|xhigh) ;;
    *)
        echo "ask_codex.sh: unknown CODEX_EFFORT '$CODEX_EFFORT'" >&2
        echo "Allowed: low medium high xhigh (max and ultra are deliberately excluded)" >&2
        exit 1
        ;;
esac

# Per-knob provenance, so the stamp says WHICH knob was left unchosen — a trailing
# "(defaulted)" on the whole line cannot distinguish the two.
CODEX_MODEL_TAG="$CODEX_MODEL"
CODEX_EFFORT_TAG="$CODEX_EFFORT"
if [ "$CODEX_MODEL_CHOSEN" -eq 0 ]; then CODEX_MODEL_TAG="$CODEX_MODEL [defaulted]"; fi
if [ "$CODEX_EFFORT_CHOSEN" -eq 0 ]; then CODEX_EFFORT_TAG="$CODEX_EFFORT [defaulted]"; fi
if [ "$CODEX_MODEL_CHOSEN" -eq 0 ] || [ "$CODEX_EFFORT_CHOSEN" -eq 0 ]; then
    echo "ask_codex.sh: depth not selected by the caller — using model=$CODEX_MODEL effort=$CODEX_EFFORT" >&2
    echo "Pick a row from the depth-selection table in doc/ai_collaboration_protocol.md and set CODEX_MODEL / CODEX_EFFORT." >&2
fi

# Resolve the per-task AI-only exchange file: ./tmp/ai_exchange/<slug>.md
# slug precedence: explicit $AI_EXCHANGE_SLUG > session tag from $CLAUDE_CODE_SESSION_ID > "scratch".
sanitize_slug() {
    printf '%s' "$1" | tr 'A-Z' 'a-z' | tr -c 'a-z0-9_' '_' | sed 's/_\{2,\}/_/g; s/^_//; s/_$//'
}
if [ -n "${AI_EXCHANGE_SLUG:-}" ]; then
    SLUG="$(sanitize_slug "$AI_EXCHANGE_SLUG")"
elif [ -n "${CLAUDE_CODE_SESSION_ID:-}" ]; then
    # session id (e.g. 798c6b0c-...) reliably reaches this subprocess; shard per session
    SLUG="sess_$(sanitize_slug "${CLAUDE_CODE_SESSION_ID:0:8}")"
else
    SLUG="scratch"
fi
[ -n "$SLUG" ] || SLUG="scratch"
EXCHANGE_DIR="$BELFEM/tmp/ai_exchange"
EXCHANGE="$EXCHANGE_DIR/$SLUG.md"
mkdir -p "$EXCHANGE_DIR"
[ -f "$EXCHANGE" ] || : > "$EXCHANGE"

# Collect prompt from argument or stdin
if [ $# -eq 0 ] || [ "$1" = "-" ]; then
    AUDIT_PROMPT=$(cat)
else
    AUDIT_PROMPT="$*"
fi

if [ -z "$AUDIT_PROMPT" ]; then
    echo "Usage: ask_codex.sh \"<audit prompt>\"  OR  ask_codex.sh - (reads stdin)" >&2
    exit 1
fi

# Prepend role context so Codex reads the protocol and applies the checklist.
# The preamble is kept short to avoid consuming too much of the context window.
FULL_PROMPT="You are the Codex AI conducting a read-only code audit for the BELFEM project.
Before answering, read these two files in the project root:
  - AGENTS.md
  - doc/ai_collaboration_protocol.md
They define your role (precision audit), the audit checklist, and the required format.

This task's AI-only exchange thread is at:
  $EXCHANGE
Read it first (it may be empty or hold prior entries) so you have the conversation context before auditing.

Key rules:
- Prefer independent verification over agreement; challenge assumptions.
- State a confidence tier (high / medium / low) and ground it in evidence.
- Format your response starting with '## Audit & Verdict' then 'Confidence: <tier>'.
- Reference specific file paths and line numbers wherever possible.
- This is a read-only audit: do not modify any files.

AUDIT REQUEST:
$AUDIT_PROMPT"

TMPOUT=$(mktemp "${TMPDIR:-/tmp}/codex_response_XXXXXX")
TMPERR=$(mktemp "${TMPDIR:-/tmp}/codex_err_XXXXXX")
TMPPROMPT=$(mktemp "${TMPDIR:-/tmp}/codex_prompt_XXXXXX")
trap 'rm -f "$TMPOUT" "$TMPERR" "$TMPPROMPT"' EXIT

# The prompt goes through a file and stdin (`codex exec -`), never through
# argv: a large prompt — an inlined review bundle broke here at ~128 KiB with
# "Argument list too long" — exceeds the kernel's per-argument limit, while
# stdin has none. The redirect also guarantees a clean EOF, so the known
# codex-exec hang on an open stdin cannot occur.
printf '%s\n' "$FULL_PROMPT" > "$TMPPROMPT"

# The two depth flags are OPTIONS and must stay ahead of the positional `-`: after it,
# `-c` would swallow the prompt marker as its value. They add four short argv words, which
# is unrelated to the E2BIG hazard above — that was the prompt itself on argv.
"$CODEX" exec \
    --sandbox read-only \
    -C "$BELFEM" \
    -m "$CODEX_MODEL" \
    -c model_reasoning_effort="$CODEX_EFFORT" \
    --output-last-message "$TMPOUT" \
    - < "$TMPPROMPT" \
    >/dev/null 2>"$TMPERR"

CODEX_EXIT=$?
if [ $CODEX_EXIT -ne 0 ]; then
    echo "codex exec failed (exit $CODEX_EXIT):" >&2
    cat "$TMPERR" >&2
    exit $CODEX_EXIT
fi

RESULT=$(cat "$TMPOUT")
if [ -z "$RESULT" ]; then
    echo "codex returned an empty response" >&2
    exit 1
fi

TIMESTAMP=$(date '+%Y-%m-%d %H:%M:%S %Z')

{
    printf '\n---\n\n'
    printf '# CODEX %s  (model=%s, effort=%s)\n' "$TIMESTAMP" "$CODEX_MODEL_TAG" "$CODEX_EFFORT_TAG"
    printf '%s\n' "$RESULT"
} >> "$EXCHANGE"

printf '%s\n' "$RESULT"
