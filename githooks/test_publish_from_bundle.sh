#!/usr/bin/env bash
# Regression test for githooks/post-commit + githooks/publish_from_bundle.sh. Run from the repo root:
#     bash githooks/test_publish_from_bundle.sh
# Builds a throwaway "host2" repo (with this repo's githooks/), a bare repo standing in for GitHub,
# and a private clone dir; never touches this repo, the real bundle or GitHub.
set -uo pipefail
SRC="$(cd "$(dirname "$0")" && pwd)"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2', want '$3'"; fail=1; fi; }
has()   { if printf '%s' "$2" | grep -q -- "$3"; then echo "ok   $1"; else echo "FAIL $1: no '$3' in: $2"; fail=1; fi; }

mkdir -p "$T/tools/repo/githooks" "$T/tools/repo/phylochemistry/R"
cp "$SRC"/pre-push "$SRC"/post-commit "$SRC"/pre-commit "$SRC"/scan_diff.py "$SRC"/publish_from_bundle.sh "$T/tools/repo/githooks/"
R="$T/tools/repo"; B="$T/tools/phylochemistry_push.bundle"; C="$T/clone"
cd "$R" && git init -q -b main && git config user.email 1+t@users.noreply.github.com && git config user.name t
printf 'Package: phylochemistry\nVersion: 1.0.0\n' > phylochemistry/DESCRIPTION; echo 'f <- 1' > phylochemistry/R/a.R
git add . && git commit -qm init
git init -q --bare "$T/github.git" && git push -q "$T/github.git" main
pub() { ( cd "$T" && bash "$R/githooks/publish_from_bundle.sh" "$@" --bundle "$B" --clone "$C" --url "$T/github.git" 2>&1 ); }   # run from outside any repo, as deploy.sh may
gh()  { git --git-dir="$T/github.git" rev-parse --short main; }

out=$(pub --push); rc=$?
check "no bundle yet: skipped, exit 0" "$rc" "0"; has "no bundle message" "$out" "no push bundle"

ln -s ../../githooks/post-commit .git/hooks/post-commit; ln -s ../../githooks/pre-commit .git/hooks/pre-commit
echo 'f <- 2' > phylochemistry/R/a.R; git add phylochemistry/R/a.R; git commit -qm "two" >/dev/null 2>&1
check "post-commit wrote the bundle" "$(git bundle list-heads "$B" | cut -c1-7)" "$(git rev-parse --short main)"

before=$(gh); out=$(pub --plan); rc=$?
check "plan exit 0" "$rc" "0"; has "plan lists the commit" "$out" "two"; has "plan shows the bump" "$out" "1.0.0 -> 1.0.1"
check "plan pushes nothing" "$(gh)" "$before"
out=$(pub --dry-run); check "dry-run pushes nothing" "$(gh)" "$before"; has "dry-run prints push" "$out" "\[dry-run\]"

out=$(pub --push); rc=$?
check "push exit 0" "$rc" "0"; check "GitHub now at host2's main" "$(gh)" "$(git rev-parse --short main)"
out=$(pub --push); has "second run: up to date" "$out" "up to date"

echo 'f <- 3' > phylochemistry/R/a.R
out=$(pub --plan); has "uncommitted host2 edit is reported" "$out" "phylochemistry/R/a.R"
git checkout -q -- phylochemistry/R/a.R

# the pre-push gate runs in the private clone: a private path blocks the push
# (the path is built at runtime so this file itself passes the real scan)
u=bustalab; echo "p <- \"/home/$u/x\"" > phylochemistry/R/b.R; git add phylochemistry/R/b.R; git commit -qm leak >/dev/null 2>&1
before=$(gh); out=$(pub --push); rc=$?
check "secret scan blocks: exit 1" "$rc" "1"; has "block named" "$out" "BLOCKED"; check "nothing pushed" "$(gh)" "$before"
git rm -q phylochemistry/R/b.R; git commit -qm unleak >/dev/null 2>&1
# history still contains the leak, so the scan keeps blocking until it is rewritten on host2 — that is the point
out=$(pub --push); check "leak in history still blocks" "$?" "1"
git reset -q --hard HEAD~2; git commit -q --allow-empty -m clean >/dev/null 2>&1

# GitHub moved on without host2: refuse
other=$(mktemp -d); git clone -q -b main "$T/github.git" "$other/o"
( cd "$other/o" && git -c user.email=1+t@users.noreply.github.com -c user.name=t commit -q --allow-empty -m elsewhere && git push -q origin main )
out=$(pub --push); rc=$?
check "diverged: exit 1" "$rc" "1"; has "diverged named" "$out" "diverged"

# GitHub ahead of a stale bundle: refused, and named as stale rather than diverged.
# First bring host2 level with GitHub (merge, then a commit so post-commit refreshes the bundle) and publish.
git pull -q --no-rebase --no-edit "$T/github.git" main >/dev/null 2>&1; git commit -q --allow-empty -m level >/dev/null 2>&1
out=$(pub --push); check "level again: push ok" "$?" "0"
( cd "$other/o" && git pull -q --no-rebase --no-edit origin main >/dev/null 2>&1 \
  && git -c user.email=1+t@users.noreply.github.com -c user.name=t commit -q --allow-empty -m ahead && git push -q origin main )
out=$(pub --push); rc=$?
check "GitHub ahead: exit 1" "$rc" "1"; has "named as ahead, not diverged" "$out" "AHEAD"

[ $fail = 0 ] && echo "ALL PASS" || { echo "FAILURES"; exit 1; }
