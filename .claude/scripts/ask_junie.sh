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
#   JUNIE_TIMEOUT    time limit in seconds (default 1800)
#   JUNIE_READ_TMP   one directory of the temporary tree that this run may read (default: none)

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
BELFEM="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
HOME_REAL="$(cd "$HOME" && pwd -P)"

# Junie keeps its terminal tools whatever --allowed-tools says, so only the sandbox holds it read-only.
# The network stays open and the keychain files and records of earlier runs stay readable: what Junie
# can read may reach the vendor. This stops a mistaken agent, not an attack on the sandbox.
SANDBOX=/usr/bin/sandbox-exec
if [ ! -x "$SANDBOX" ]; then
    echo "ask_junie.sh: $SANDBOX not found. Junie cannot be held read-only on this system; not run." >&2
    exit 1
fi

# Validate before the run, so a typo costs nothing.
JUNIE_MODEL_CHOSEN=1; JUNIE_EFFORT_CHOSEN=1
[ -z "${JUNIE_MODEL:-}" ]  && JUNIE_MODEL_CHOSEN=0
[ -z "${JUNIE_EFFORT:-}" ] && JUNIE_EFFORT_CHOSEN=0
case "${JUNIE_EFFORT:-}" in
    ""|low|medium|high|xhigh) ;;
    *) echo "ask_junie.sh: unknown JUNIE_EFFORT '$JUNIE_EFFORT' (allowed: low medium high xhigh)" >&2; exit 1 ;;
esac
if [ "$JUNIE_MODEL_CHOSEN" -eq 0 ] || [ "$JUNIE_EFFORT_CHOSEN" -eq 0 ]; then
    echo "ask_junie.sh: depth not fully selected by the caller — unset knobs use Junie's defaults" >&2
fi
TOOLS="${JUNIE_TOOLS:-open,open_entire_file,scroll_down,scroll_up,glob_search,grep_search}"
MAX_STEPS="${JUNIE_MAX_STEPS:-40}"
TIMEOUT="${JUNIE_TIMEOUT:-1800}"
for n in "$MAX_STEPS" "$TIMEOUT"; do
    case "$n" in
        ""|*[!0-9]*|0*) echo "ask_junie.sh: JUNIE_MAX_STEPS and JUNIE_TIMEOUT must be positive integers" >&2; exit 1 ;;
    esac
done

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
mkdir -p "$EXCHANGE_DIR" && : >> "$EXCHANGE" || exit 1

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
A sandbox blocks writes and the directories literature/, nonfree/ and tmp/ (except the thread below). If access is
refused, do not look for another way; say in your answer what you could not read.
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

RUN=$(mktemp -d "${TMPDIR:-/tmp}/ask_junie_XXXXXX") && RUN="$(cd "$RUN" && pwd -P)" || exit 1
trap 'rm -rf -- "${RUN:?}"' EXIT
TMPJSON="$RUN/out.json"
TMPERR="$RUN/err.txt"
PROFILE="$RUN/profile.sb"

# A quote or backslash in a path would change the meaning of the profile.
real_dir() { ( cd "$1" 2>/dev/null && pwd -P ); }
for p in "$BELFEM" "$HOME_REAL" "$RUN" "$EXCHANGE" "$JUNIE" "${JUNIE_READ_TMP:-}"; do
    case "$p" in
        *[\"\\]*) echo "ask_junie.sh: cannot sandbox a path with a quote or backslash: $p" >&2; exit 1 ;;
    esac
done
sb_path() { printf '(subpath "%s")' "$1"; }
GIT_COMMON="$(cd "$BELFEM" && real_dir "$(git rev-parse --git-common-dir 2>/dev/null)")"
[ -n "$GIT_COMMON" ] || GIT_COMMON="$BELFEM/.git"
READ_TMP=""
if [ -n "${JUNIE_READ_TMP:-}" ]; then
    READ_TMP="$(cd "$BELFEM" && real_dir "$JUNIE_READ_TMP")"
    case "$READ_TMP" in
        "$BELFEM"/tmp/?*) ;;
        *) echo "ask_junie.sh: JUNIE_READ_TMP must be a directory below tmp/: $JUNIE_READ_TMP" >&2; exit 1 ;;
    esac
fi

# The last matching rule wins, so the order below matters.
{
    echo '(version 1)'
    echo '(allow default)'
    echo '(deny file-write*)'
    echo "(allow file-write* $(sb_path "$RUN") (literal \"/dev/null\") (literal \"/dev/tty\"))"
    # run records only: settings, extensions, skills and instructions stay as the user left them
    for f in sessions logs misc instances processes history.jsonl; do
        echo "(allow file-write* $(sb_path "$HOME_REAL/.junie/$f"))"
    done
    echo "(deny file-read-data $(sb_path /Users) $(sb_path "$HOME_REAL") $(sb_path /Volumes) $(sb_path /private/tmp) $(sb_path /private/var/tmp) $(sb_path /private/var/folders))"
    for d in "$BELFEM" "$GIT_COMMON" "$RUN" "$HOME_REAL/.junie" "$HOME_REAL/.local/share/junie" \
             "$HOME_REAL/Library/Keychains"; do
        echo "(allow file-read-data $(sb_path "$d"))"
    done
    echo "(allow file-read-data $(sb_path "$(real_dir "$(dirname "$JUNIE")")/$(basename "$JUNIE")"))"
    # without its lookup cache every call of /usr/bin/git takes seconds
    echo '(allow file-read-data file-write* (regex #"^/private/var/folders/[^/]+/[^/]+/T/xcrun_db(-[A-Za-z0-9]+)?$"))'
    echo "(deny file-write* (literal \"$PROFILE\"))"
    echo "(deny file-read-data $(sb_path "$BELFEM/tmp"))"
    echo "(allow file-read-data $(sb_path "$EXCHANGE"))"
    [ -n "$READ_TMP" ] && echo "(allow file-read-data $(sb_path "$READ_TMP"))"
    for d in literature nonfree; do
        echo "(deny file-read-data $(sb_path "$BELFEM/$d"))"
        r="$(real_dir "$BELFEM/$d")" && echo "(deny file-read-data $(sb_path "$r"))"
    done
    # ways to have another process act outside the sandbox, and the stored git password
    echo '(deny appleevent-send)'
    echo '(deny lsopen)'
    echo '(deny job-creation)'
    echo "(deny network-outbound (remote unix-socket (subpath \"$HOME_REAL\")) (remote unix-socket (subpath \"/private/tmp\")) (remote unix-socket (literal \"/private/var/run/docker.sock\")))"
    echo '(deny process-exec (regex #"/git-credential-[^/]*$"))'
} > "$PROFILE" || exit 1

# runs a command in its own process group; the group ends with the command or at the time limit ( exit 124 )
LIMITER='my $t = shift; my $p = fork; defined $p or exit 125;
    if( !$p ){ setpgrp( 0, 0 ); exec @ARGV; exit 127 }
    my $stop = sub { kill "TERM", -$p; sleep 2; kill "KILL", -$p; exit $_[0] };
    $SIG{ALRM} = sub { $stop->( 124 ) }; $SIG{INT} = sub { $stop->( 130 ) }; $SIG{TERM} = sub { $stop->( 143 ) };
    alarm $t; waitpid $p, 0; my $s = $?; alarm 0; kill "KILL", -$p;
    exit( $s & 127 ? 128 + ( $s & 127 ) : $s >> 8 )'

sandboxed() {
    ( cd "$BELFEM" && env -i HOME="$HOME_REAL" USER="${USER:-}" LOGNAME="${LOGNAME:-}" PATH="$PATH" \
        LANG="${LANG:-en_US.UTF-8}" TERM="${TERM:-dumb}" SHELL=/bin/bash TMPDIR="$RUN" \
        JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$RUN" \
        GIT_CONFIG_GLOBAL=/dev/null GIT_TERMINAL_PROMPT=0 GIT_OPTIONAL_LOCKS=0 \
        ${JUNIE_API_KEY:+JUNIE_API_KEY="$JUNIE_API_KEY"} \
        /usr/bin/perl -e "$LIMITER" "$TIMEOUT" "$SANDBOX" -f "$PROFILE" "$@" )
}

# The sandbox has to start, block a write to the repository, and block the protected reads.
if ! sandboxed /usr/bin/touch "$RUN/probe" || ! sandboxed /bin/ls "$BELFEM/" >/dev/null; then
    echo "ask_junie.sh: the sandbox does not start, or blocks what Junie needs; Junie not run." >&2
    exit 1
fi
PROBE="$BELFEM/.ask_junie_probe_$(basename "$RUN")"
if sandboxed /usr/bin/touch "$PROBE" 2>/dev/null || [ -e "$PROBE" ]; then
    rm -f -- "$PROBE"
    echo "ask_junie.sh: the sandbox let a write to the repository through; Junie not run." >&2
    exit 1
fi
for d in literature nonfree; do
    if [ -d "$BELFEM/$d" ] && sandboxed /bin/ls "$BELFEM/$d/" >/dev/null 2>&1; then
        echo "ask_junie.sh: the sandbox let a read of $d/ through; Junie not run." >&2
        exit 1
    fi
done

if [ "$JUNIE_MODEL_CHOSEN" -eq 1 ]; then
    MODELS="$(sandboxed "$JUNIE" list-models 2>"$TMPERR" </dev/null)"
    MODELS_EXIT=$?
    if [ $MODELS_EXIT -ne 0 ]; then
        echo "ask_junie.sh: \`junie list-models\` failed (exit $MODELS_EXIT):" >&2
        cat "$TMPERR" >&2
        exit $MODELS_EXIT
    fi
    if ! printf '%s\n' "$MODELS" | grep -qF "\"id\": \"$JUNIE_MODEL\""; then
        echo "ask_junie.sh: JUNIE_MODEL '$JUNIE_MODEL' not in \`junie list-models\`" >&2
        exit 1
    fi
fi

ARGS=(--skip-update-check --project "$BELFEM" --mcp-default-locations=false --max-steps="$MAX_STEPS"
      --allowed-tools="$TOOLS" --output-format=json --json-output-file="$TMPJSON")
[ "$JUNIE_MODEL_CHOSEN" -eq 1 ]  && ARGS+=(--model="$JUNIE_MODEL")
[ "$JUNIE_EFFORT_CHOSEN" -eq 1 ] && ARGS+=(--effort="$JUNIE_EFFORT")

sandboxed "$JUNIE" "${ARGS[@]}" "$FULL_PROMPT" >/dev/null 2>"$TMPERR" </dev/null
JUNIE_EXIT=$?

if [ $JUNIE_EXIT -ne 0 ]; then
    echo "junie failed (exit $JUNIE_EXIT):" >&2
    cat "$TMPERR" >&2
    exit $JUNIE_EXIT
fi

# Result text and the model(s) that actually answered, from the run's own usage record.
RESULT=$(python3 -I -c 'import json,sys; r=json.load(open(sys.argv[1])).get("result"); print(r if isinstance(r,str) else "")' "$TMPJSON" 2>/dev/null)
USED=$(python3 -I -c 'import json,sys; print("+".join(u["model"] for u in json.load(open(sys.argv[1])).get("llmUsage",[])))' "$TMPJSON" 2>/dev/null)
if [ -z "$RESULT" ]; then
    echo "junie returned an empty response (it may have reached JUNIE_MAX_STEPS=$MAX_STEPS)" >&2
    exit 1
fi

MODEL_TAG="${JUNIE_MODEL:-defaulted}"; EFFORT_TAG="${JUNIE_EFFORT:-defaulted}"
[ "$JUNIE_MODEL_CHOSEN" -eq 0 ]  && MODEL_TAG="[defaulted]"
[ "$JUNIE_EFFORT_CHOSEN" -eq 0 ] && EFFORT_TAG="[defaulted]"
ENTRY="$(printf '\n---\n\n# JUNIE %s  (model=%s, effort=%s, served_by=%s)\n%s\n_' "$(date '+%Y-%m-%d %H:%M:%S %Z')" \
    "$MODEL_TAG" "$EFFORT_TAG" "${USED:-unknown}" "$RESULT")"
printf '%s\n' "$RESULT"
if ! printf '%s' "${ENTRY%_}" >> "$EXCHANGE"; then
    echo "ask_junie.sh: the answer could not be recorded in $EXCHANGE" >&2
    exit 1
fi
