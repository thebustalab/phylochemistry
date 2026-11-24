#!/usr/bin/env bash
#
# publish_from_bundle.sh — push this repo's `main` to GitHub from the Mac, via the host2 bundle.
#
# Called by the website's deploy.sh (step "package"), so one command publishes everything outward
# facing. The repo's git home is host2 and Syncthing never carries .git/, so host2's post-commit hook
# writes ../phylochemistry_push.bundle into the synced tree; this script fetches that bundle into a
# private clone OUTSIDE the synced tree and pushes it to GitHub. The clone is disposable: host2 is the
# authority, so its `main` is reset to the bundle every run. This repo's pre-push gate (secret,
# identity and image scan) is installed in the clone and runs on the push as usual.
#
# Usage:  publish_from_bundle.sh --plan | --push | --dry-run   [--bundle F] [--clone D] [--url U]
#   --plan     list what a push would send (read-only apart from refreshing the private clone)
#   --push     push it
#   --dry-run  as --plan, then print the push command instead of running it
# Defaults: --bundle <this repo>/../phylochemistry_push.bundle, --clone ~/.cache/phylochemistry_push,
#           --url https://github.com/thebustalab/phylochemistry.git
# Credentials: uses deploy.sh's exported deploy_git() (DEPLOY_GIT_PAT) when present, else plain git.
# Exit: 0 = nothing to do / pushed / planned; 1 = refused or failed (reason printed).
# Regression test: bash githooks/test_publish_from_bundle.sh

set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUNDLE="$(dirname "$HERE")/phylochemistry_push.bundle"
CLONE="${PHYLOCHEM_PUSH_CLONE:-$HOME/.cache/phylochemistry_push}"
URL="https://github.com/thebustalab/phylochemistry.git"
MODE=""
while [ $# -gt 0 ]; do
    case "$1" in
        --plan|--push|--dry-run) MODE="${1#--}" ;;
        --bundle) BUNDLE="$2"; shift ;;
        --clone) CLONE="$2"; shift ;;
        --url) URL="$2"; shift ;;
        -h|--help) sed -n '2,24p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "publish_from_bundle: unknown option $1 (try --help)" >&2; exit 2 ;;
    esac
    shift
done
[ -n "$MODE" ] || { echo "publish_from_bundle: say --plan, --push or --dry-run (try --help)" >&2; exit 2; }

say() { printf '   %s\n' "$1"; }
fail() { printf '   phylochemistry: %s\n' "$1" >&2; exit 1; }
gitp() { if declare -F deploy_git >/dev/null; then deploy_git "$@"; else git "$@"; fi; }

[ -f "$BUNDLE" ] || { say "no push bundle at $BUNDLE (nothing committed on host2 since the hook went in?) — skipped"; exit 0; }
git bundle list-heads "$BUNDLE" >/dev/null 2>&1 || fail "the bundle at $BUNDLE is unreadable (mid-sync?). Re-run in a minute."

if [ ! -d "$CLONE/.git" ]; then
    mkdir -p "$(dirname "$CLONE")"
    git clone -q -b main "$BUNDLE" "$CLONE" || fail "could not clone the bundle into $CLONE"
fi
git -C "$CLONE" remote set-url origin "$BUNDLE"
if git -C "$CLONE" remote get-url github >/dev/null 2>&1; then
    git -C "$CLONE" remote set-url github "$URL"
else
    git -C "$CLONE" remote add github "$URL"
fi
git -C "$CLONE" fetch -q origin main 2>/dev/null || fail "could not read main from the bundle"
git -C "$CLONE" checkout -q -f -B main origin/main || fail "could not check out the bundle's main"
ln -sf ../../githooks/pre-push "$CLONE/.git/hooks/pre-push"

gitp -C "$CLONE" fetch -q github main 2>/dev/null || fail "could not fetch main from $URL (network, or DEPLOY_GIT_PAT lacks this repo)"
NEW=$(git -C "$CLONE" rev-parse main)
REMOTE=$(git -C "$CLONE" rev-parse github/main)

# Edits on host2 that are not committed are not in the bundle, so they will not be published.
pending=$(git --git-dir="$CLONE/.git" --work-tree="$HERE" diff --name-only main -- phylochemistry bustalab compat githooks 2>/dev/null)
if [ -n "$pending" ]; then
    say "not committed on host2, so NOT published:"
    printf '%s\n' "$pending" | head -10 | sed 's/^/     /'
fi

if [ "$NEW" = "$REMOTE" ]; then
    say "phylochemistry: GitHub is up to date ($(git -C "$CLONE" rev-parse --short main))"
    exit 0
fi
if ! git -C "$CLONE" merge-base --is-ancestor "$REMOTE" "$NEW"; then
    if git -C "$CLONE" merge-base --is-ancestor "$NEW" "$REMOTE"; then
        fail "GitHub is AHEAD of the bundle (stale bundle still syncing, or a push from elsewhere). Nothing pushed; re-run in a minute."
    fi
    fail "GitHub's main has commits host2's main does not (diverged). Resolve on host2; nothing pushed."
fi

say "phylochemistry: $(git -C "$CLONE" rev-list --count "$REMOTE..$NEW") commit(s) to publish:"
git -C "$CLONE" log --oneline "$REMOTE..$NEW" | head -15 | sed 's/^/     /'
ver() { git -C "$CLONE" show "$1:$2/DESCRIPTION" 2>/dev/null | sed -n 's/^Version:[[:space:]]*//p'; }
for p in phylochemistry bustalab; do
    a=$(ver "$REMOTE" "$p"); b=$(ver "$NEW" "$p")
    [ -n "$b" ] && [ "$a" != "$b" ] && say "  $p $a -> $b"
done

case "$MODE" in
    plan)
        # catch a token that cannot push here before Proceed?, not after the site is live (runs the gate too)
        chk=$(gitp -C "$CLONE" push --dry-run github main:main 2>&1) \
            || { printf '%s\n' "$chk" | tail -8 | sed 's/^/     /'; fail "a test push was refused (token lacks thebustalab/phylochemistry, or the secret scan blocked)."; }
        say "push access OK"; exit 0 ;;
    dry-run) say "[dry-run] git -C $CLONE push github main:main"; exit 0 ;;
esac
out=$(gitp -C "$CLONE" push github main:main 2>&1); rc=$?
printf '%s\n' "$out" | sed 's/^/     /'
[ "$rc" = "0" ] || fail "push failed (see above). A 'pre-push: BLOCKED' is the repo's secret scan, not credentials."
say "phylochemistry pushed; r-universe rebuilds in about an hour: https://thebustalab.r-universe.dev"
