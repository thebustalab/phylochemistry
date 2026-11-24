#!/usr/bin/env bash
# Regression test for githooks/pre-commit (automatic patch-version bump). Run from the repo root:
#     bash githooks/test_pre_commit.sh
# Builds a throwaway repo; never touches this one.
set -uo pipefail
HOOK="$(cd "$(dirname "$0")" && pwd)/pre-commit"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2', want '$3'"; fail=1; fi; }
ver() { git -C "$T" show "HEAD:$1/DESCRIPTION" | sed -n 's/^Version: *//p'; }

cd "$T" && git init -q && git config user.email t@example.com && git config user.name t
mkdir -p phylochemistry/R bustalab/R
printf 'Package: phylochemistry\nVersion: 1.0.0\nTitle: x\n' > phylochemistry/DESCRIPTION
printf 'Package: bustalab\nVersion: 0.1.9\n' > bustalab/DESCRIPTION
echo 'f <- 1' > phylochemistry/R/a.R; echo 'g <- 1' > bustalab/R/b.R; echo readme > README.md
git add . && git commit -qm init                      # hook not installed yet
ln -s "$HOOK" .git/hooks/pre-commit

echo 'f <- 2' > phylochemistry/R/a.R; git add phylochemistry/R/a.R; git commit -qm code >/dev/null
check "code change bumps patch" "$(ver phylochemistry)" "1.0.1"
check "other package untouched" "$(ver bustalab)" "0.1.9"
check "working tree matches" "$(sed -n 's/^Version: *//p' phylochemistry/DESCRIPTION)" "1.0.1"

echo more >> README.md; git add README.md; git commit -qm docs >/dev/null
check "non-code change does not bump" "$(ver phylochemistry)" "1.0.1"

echo 'g <- 2' > bustalab/R/b.R; git add bustalab/R/b.R; git commit -qm b >/dev/null
check "0.1.9 -> 0.1.10" "$(ver bustalab)" "0.1.10"

sed -i 's/^Version: .*/Version: 1.1.0/' phylochemistry/DESCRIPTION; echo 'f <- 3' > phylochemistry/R/a.R
git add phylochemistry; git commit -qm minor >/dev/null
check "a deliberate bump wins" "$(ver phylochemistry)" "1.1.0"

# an unstaged DESCRIPTION edit is neither committed nor lost
echo 'Note: wip' >> phylochemistry/DESCRIPTION; echo 'f <- 4' > phylochemistry/R/a.R
git add phylochemistry/R/a.R; git commit -qm keep >/dev/null
check "unstaged edit not committed" "$(git show HEAD:phylochemistry/DESCRIPTION | grep -c wip)" "0"
check "unstaged edit kept" "$(grep -c wip phylochemistry/DESCRIPTION)" "1"
check "bumped past the wip" "$(ver phylochemistry)" "1.1.1"
git checkout -q -- phylochemistry/DESCRIPTION 2>/dev/null; sed -i '/wip/d' phylochemistry/DESCRIPTION

# git commit <paths> uses a temporary index the bump can't escape: refused, nothing committed
echo 'f <- 5' > phylochemistry/R/a.R
git commit -qm paths phylochemistry/R/a.R >/dev/null 2>&1; check "commit <paths> refused" "$?" "1"
check "nothing committed" "$(ver phylochemistry)" "1.1.1"
git add phylochemistry/R/a.R; git commit -qm staged >/dev/null
check "then add + commit bumps" "$(ver phylochemistry)" "1.1.2"
check "real index agrees with HEAD" "$(git diff --cached --name-only)" ""

echo 'f <- 5b' > phylochemistry/R/a.R; git commit -qam all >/dev/null
check "commit -a bumps" "$(ver phylochemistry)" "1.1.3"
check "index agrees after -a" "$(git diff --cached --name-only)" ""

echo 'f <- 6' > phylochemistry/R/a.R; git add phylochemistry/R/a.R; SKIP_VERSION_BUMP=1 git commit -qm skip >/dev/null
check "SKIP_VERSION_BUMP skips" "$(ver phylochemistry)" "1.1.3"

[ $fail = 0 ] && echo "ALL PASS" || { echo "FAILURES"; exit 1; }
