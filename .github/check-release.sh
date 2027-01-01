#!/usr/bin/env bash
# Check that VERSION and the top section of CHANGELOG.md match a release tag.
# Run from the repository root, also before tagging: .github/check-release.sh v1.2.3
set -euo pipefail

tag=${1:?usage: $0 <tag>}
expected=${tag#v}
version=$(cat VERSION)
section=$(awk '/^## /{print; exit}' CHANGELOG.md)
status=0

if [[ $version != "$expected" ]]; then
  echo "VERSION is '$version', expected '$expected'" >&2
  status=1
fi
if [[ $section != "## $expected" ]]; then
  echo "Top section of CHANGELOG.md is '$section', expected '## $expected'" >&2
  status=1
fi
[[ $status -eq 0 ]] && echo "VERSION and CHANGELOG.md match $tag"
exit $status
