#!/usr/bin/env bash
# ask_junie.sh — request an independent audit from JetBrains Junie CLI and record it in the
# AI-only exchange. Junie is a model-agnostic agent harness: the same wrapper can seat
# Claude, GPT, Gemini or Grok models, so it is a fourth voice or a substitute seat, not a
# replacement for the Codex and Grok seats.
#
# Usage:
#   ask_junie.sh "Audit this specific claim or file section..."
#   ask_junie.sh -      (reads prompt from stdin)
#   AI_EXCHANGE_SLUG=periodic_thin_cut ask_junie.sh "..."   # pin the per-task topic file
#   JUNIE_BIN=/path/to/junie ask_junie.sh "..."             # override the CLI location
#
# Depth selection (set both; the stamp says which knob was left unchosen):
#   JUNIE_MODEL   any id from `junie list-models` (unset: Junie's own default, stamped [defaulted];
#                 the model that actually answered is read back from the run's usage record)
#   JUNIE_EFFORT  low|medium|high|xhigh (unset: the model's default, stamped [defaulted])
#   JUNIE_TOOLS   comma-separated --allowed-tools list (default: open, open_entire_file,
#                 scroll_down, scroll_up, glob_search, grep_search; bash is withheld but see below)
#   JUNIE_MAX_STEPS  agent step cap (default 40)
#
# Read-only is NOT enforced by the CLI. Junie has no sandbox flag, and its terminal tools
# always stay available under --allowed-tools. The preamble forbids writes, and the wrapper
# checks `git status --porcelain` before and after the run, failing loudly if the tree moved.
# Do not run it while another session has uncommitted edits you cannot tell apart.

set -u

if [ -n "${JUNIE_BIN:-}" ]; then
    JUNIE="$JUNIE_BIN"
elif command -v junie >/dev/null 2>&1; then
    JUNIE="$(command -v junie)"
else
    JUNIE="$HOME/.local/bin/junie"
fi
if [ ! -x "$JUNIE" ]; then
    echo "ask_junie.sh: Junie CLI not found or not executable: $JUNIE" >&2
    echo "Install Junie CLI, put it on \$PATH, or set JUNIE_BIN=/path/to/junie." >&2
    exit 1
fi
BELFEM="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Validate before reading the prompt, so a typo costs nothing.
JUNIE_MODEL_CHOSEN=1; JUNIE_EFFORT_CHOSEN=1
[ -z "${JUNIE_MODEL:-}" ]  && JUNIE_MODEL_CHOSEN=0
[ -z "${JUNIE_EFFORT:-}" ] && JUNIE_EFFORT_CHOSEN=0
case "${JUNIE_EFFORT:-}" in
    ""|low|medium|high|xhigh) ;;
    *) echo "ask_junie.sh: unknown JUNIE_EFFORT '$JUNIE_EFFORT' (allowed: low medium high xhigh)" >&2; exit 1 ;;
esac
if [ "$JUNIE_MODEL_CHOSEN" -eq 1 ]; then
    if ! "$JUNIE" list-models 2>/dev/null | grep -q "\"id\": \"$JUNIE_MODEL\""; then
        echo "ask_junie.sh: JUNIE_MODEL '$JUNIE_MODEL' not in \`junie list-models\`" >&2
        exit 1
    fi
fi
if [ "$JUNIE_MODEL_CHOSEN" -eq 0 ] || [ "$JUNIE_EFFORT_CHOSEN" -eq 0 ]; then
    echo "ask_junie.sh: depth not fully selected by the caller — unset knobs use Junie's defaults" >&2
fi
TOOLS="${JUNIE_TOOLS:-open,open_entire_file,scroll_down,scroll_up,glob_search,grep_search}"
MAX_STEPS="${JUNIE_MAX_STEPS:-40}"

sanitize_slug() {
    printf '%s' "$1" | tr 'A-Z' 'a-z' | tr -c 'a-z0-9_' '_' | sed 's/_\{2,\}/_/g; s/^_//; s/_$//'
}
if [ -n "${AI_EXCHANGE_SLUG:-}" ]; then
    SLUG="$(sanitize_slug "$AI_EXCHANGE_SLUG")"
elif [ -n "${CLAUDE_CODE_SESSION_ID:-}" ]; then
    SLUG="sess_$(sanitize_slug "${CLAUDE_CODE_SESSION_ID:0:8}")"
else
    SLUG="scratch"
fi
[ -n "$SLUG" ] || SLUG="scratch"
EXCHANGE_DIR="$BELFEM/tmp/ai_exchange"
EXCHANGE="$EXCHANGE_DIR/$SLUG.md"
mkdir -p "$EXCHANGE_DIR"
[ -f "$EXCHANGE" ] || : > "$EXCHANGE"

if [ $# -eq 0 ] || [ "$1" = "-" ]; then
    AUDIT_PROMPT=$(cat)
else
    AUDIT_PROMPT="$*"
fi
if [ -z "$AUDIT_PROMPT" ]; then
    echo "Usage: ask_junie.sh \"<audit prompt>\"  OR  ask_junie.sh - (reads stdin)" >&2
    exit 1
fi

FULL_PROMPT="You are the Junie AI conducting a strictly read-only code audit for the BELFEM project.
You must not create, modify, move or delete any file, and must not run build, install or git-mutating commands.
Before answering, read these two files in the project root:
  - AGENTS.md
  - doc/ai_collaboration_protocol.md
They define your role (precision audit), the audit checklist, and the required format.

This task's AI-only exchange thread is at:
  $EXCHANGE
Read it first (it may be empty) for conversation context. Do not write to it; the caller records your answer.

Key rules:
- Prefer independent verification over agreement; challenge assumptions.
- State a confidence tier (high / medium / low) and ground it in evidence.
- Format your response starting with '## Audit & Verdict' then 'Confidence: <tier>'.
- Reference specific file paths and line numbers wherever possible.

AUDIT REQUEST:
$AUDIT_PROMPT"

TMPJSON=$(mktemp "${TMPDIR:-/tmp}/junie_json_XXXXXX")
TMPERR=$(mktemp "${TMPDIR:-/tmp}/junie_err_XXXXXX")
BEFORE=$(mktemp "${TMPDIR:-/tmp}/junie_before_XXXXXX")
AFTER=$(mktemp "${TMPDIR:-/tmp}/junie_after_XXXXXX")
trap 'rm -f "$TMPJSON" "$TMPERR" "$BEFORE" "$AFTER"' EXIT

snapshot() { ( cd "$BELFEM" && git status --porcelain=v1 -uall 2>/dev/null | grep -v '^?? tmp/' | while read -r l; do
    f="${l:3}"; printf '%s %s\n' "$l" "$(shasum "$f" 2>/dev/null | cut -c1-16)"; done ); }
snapshot > "$BEFORE"

ARGS=(--skip-update-check --project "$BELFEM" --max-steps="$MAX_STEPS"
      --allowed-tools="$TOOLS" --output-format=json --json-output-file="$TMPJSON")
[ "$JUNIE_MODEL_CHOSEN" -eq 1 ]  && ARGS+=(--model="$JUNIE_MODEL")
[ "$JUNIE_EFFORT_CHOSEN" -eq 1 ] && ARGS+=(--effort="$JUNIE_EFFORT")

"$JUNIE" "${ARGS[@]}" "$FULL_PROMPT" >/dev/null 2>"$TMPERR" </dev/null
JUNIE_EXIT=$?

snapshot > "$AFTER"
if ! cmp -s "$BEFORE" "$AFTER"; then
    echo "ask_junie.sh: WARNING — the working tree changed during the read-only run:" >&2
    diff "$BEFORE" "$AFTER" >&2
fi
if [ $JUNIE_EXIT -ne 0 ]; then
    echo "junie failed (exit $JUNIE_EXIT):" >&2
    cat "$TMPERR" >&2
    exit $JUNIE_EXIT
fi

# Result text and the model(s) that actually answered, from the run's own usage record.
RESULT=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1])).get("result",""))' "$TMPJSON" 2>/dev/null)
USED=$(python3 -I -c 'import json,sys; print("+".join(u["model"] for u in json.load(open(sys.argv[1])).get("llmUsage",[])))' "$TMPJSON" 2>/dev/null)
if [ -z "$RESULT" ]; then
    echo "junie returned an empty response" >&2
    exit 1
fi

MODEL_TAG="${JUNIE_MODEL:-defaulted}"; EFFORT_TAG="${JUNIE_EFFORT:-defaulted}"
[ "$JUNIE_MODEL_CHOSEN" -eq 0 ]  && MODEL_TAG="[defaulted]"
[ "$JUNIE_EFFORT_CHOSEN" -eq 0 ] && EFFORT_TAG="[defaulted]"
{
    printf '\n---\n\n'
    printf '# JUNIE %s  (model=%s, effort=%s, served_by=%s)\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$MODEL_TAG" "$EFFORT_TAG" "${USED:-unknown}"
    printf '%s\n' "$RESULT"
} >> "$EXCHANGE"

printf '%s\n' "$RESULT"
