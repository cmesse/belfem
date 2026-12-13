#!/usr/bin/env bash
# review_status.sh — commits since the last auto-review entry, reviews not merged, open P0 flags.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXDIR="$ROOT/tmp/ai_exchange"
AR="$EXDIR/autoreview.md"
FLAG="$EXDIR/AUTOREVIEW_P0.flag"

LAST=""
if [ -f "$AR" ]; then
    LAST="$(grep -oE '^## commit [0-9a-f]{7,40}' "$AR" | tail -1 | awk '{ print $3 }' || true)"
fi

if [ -n "$LAST" ] && git -C "$ROOT" cat-file -e "$LAST" 2>/dev/null; then
    N="$(git -C "$ROOT" rev-list --count "$LAST..HEAD")"
    echo "commits since last auto-review: $N (last reviewed: ${LAST:0:12})"
else
    echo "commits since last auto-review: unknown (no auto-review entries yet)"
fi

# A receipt is empty while its auditor runs; the merge removes it.
for R in "$EXDIR"/autoreview_[0-9a-f]*_*.md; do
    if [ -s "$R" ]; then echo "audit waiting for its merge into autoreview.md: $R"
    elif [ -e "$R" ]; then echo "review running or interrupted: $R"
    fi
done
[ ! -d "$EXDIR/.autoreview.lock" ] ||
    echo "merge lock present (stale if no review is running): $EXDIR/.autoreview.lock"

if [ -s "$FLAG" ]; then
    echo "OPEN P0 FLAGS ($FLAG):"
    cat "$FLAG"
else
    echo "no open P0 flags"
fi
