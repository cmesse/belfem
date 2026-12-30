#!/usr/bin/env bash
# test_cross_review_merge.sh [script]: keeps the audits if cross_review.sh cannot write the thread.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT="${1:-$HERE/cross_review.sh}"
T="$(mktemp -d "${TMPDIR:-/tmp}/cross_review_test.XXXXXX")"
trap 'chmod -R u+w "$T"; rm -rf "$T"' EXIT
mkdir -p "$T/scripts" "$T/.claude/scripts" "$T/tmp/ai_exchange"
cp "$SCRIPT" "$T/scripts/cross_review.sh"
: > "$T/scripts/scls_env.sh"
for V in codex grok; do
    printf '#!/usr/bin/env bash\ncat > /dev/null\necho "audit text of %s" > "%s/tmp/ai_exchange/$AI_EXCHANGE_SLUG.md"\n' "$V" "$T" \
        > "$T/.claude/scripts/ask_$V.sh"
done
chmod +x "$T/.claude/scripts/"*.sh "$T/scripts/cross_review.sh"
echo subject > "$T/subject.md"
git -C "$T" init -q && git -C "$T" add subject.md &&
    git -C "$T" -c user.name=t -c user.email=t@localhost commit -q -m t
EX="$T/tmp/ai_exchange"
export CODEX_MODEL=gpt-6.1-terra CODEX_EFFORT=low GROK_MODEL=grok-4.7 GROK_EFFORT=low AI_EXCHANGE_SLUG=thread
BAD=0; N=0
check() { N=$(( N + 1 )); if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: expected $2, got $3"; BAD=1; fi; }
files() { ls "$EX"/$1 2>/dev/null | wc -l | tr -d ' '; }
count() { grep -l "audit text" "$EX"/$1 2>/dev/null | wc -l | tr -d ' '; }

echo old > "$EX/thread.md"; chmod 444 "$EX/thread.md"
"$T/scripts/cross_review.sh" --jury "$T/subject.md" > "$T/out" 2> "$T/err"; RC=$?
check "jury, thread not writable: status" 3 "$RC"
check "jury, thread not writable: both audits kept" 2 "$(count 'thread_jury_*')"
check "jury, thread not writable: the files are named" 1 "$(grep -c 'audits are kept in' "$T/err")"
check "jury, thread not writable: lock released" 0 "$(ls -A "$EX" | grep -c lock)"

rm -f "$EX"/thread*
"$T/scripts/cross_review.sh" --jury "$T/subject.md" > "$T/out" 2> "$T/err"; RC=$?
check "jury: status" 0 "$RC"
check "jury: both audits in the thread" 2 "$(grep -c 'audit text' "$EX/thread.md")"
check "jury: both audits printed" 2 "$(grep -c 'audit text' "$T/out")"
check "jury: no file left" 0 "$(files 'thread_jury_*')"

echo old > "$EX/autoreview.md"; chmod 444 "$EX/autoreview.md"
"$T/scripts/cross_review.sh" --quick HEAD > "$T/out" 2> "$T/err"; RC=$?
check "quick, file not writable: status" 3 "$RC"
check "quick, file not writable: audit kept" 1 "$(count 'autoreview_*')"
check "quick, file not writable: lock released" 0 "$(ls -A "$EX" | grep -c lock)"
rm -f "$EX"/autoreview*
"$T/scripts/cross_review.sh" --quick HEAD > "$T/out" 2> "$T/err"; RC=$?
check "quick: status" 0 "$RC"
check "quick: audit in the file" 1 "$(grep -c 'audit text' "$EX/autoreview.md")"
check "quick: no file left" 0 "$(files 'autoreview_*')"

echo "$N checks"
exit $BAD
