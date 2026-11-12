#!/usr/bin/env bash
set -euo pipefail

here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"

if [ ! -x "$here/searcher" ]; then
  "$here/build.sh"
fi

exec "$here/searcher" "$@"
