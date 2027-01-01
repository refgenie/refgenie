#!/usr/bin/env bash
# Re-vendor vitals (the /health/live and /health/ready routes) from the
# api-vitals checkout, byte-for-byte. Never edit the vendored copy.
#
#   scripts/vendor-vitals.sh [path/to/api-vitals]   # default: ../../../assistant/webdev/api-vitals from the repo
#
# Exit codes: 0 copied; 2 no vitals at that path.
set -euo pipefail
# --help prints the comment block at the top of this file, lines 2 to 7.
[[ "${1:-}" == -h || "${1:-}" == --help ]] && { sed -n '2,7p' "$0" | cut -c3-; exit 0; }

DEST="refgenie/server/vendor/vitals"

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
UPSTREAM="${1:-$REPO/../../../assistant/webdev/api-vitals}"
[[ -d "$UPSTREAM" ]] || { echo "no folder $UPSTREAM; pass the path to api-vitals" >&2; exit 2; }
SRC="$(cd "$UPSTREAM" && pwd)/src/vitals"
[[ -f "$SRC/__init__.py" ]] || { echo "no vitals at $SRC; pass the path to api-vitals" >&2; exit 2; }

dest="$REPO/$DEST"
mkdir -p "$dest"
rsync -a --delete --exclude='__pycache__' "$SRC/" "$dest/"
echo "vendored vitals $(sed -n 's/^__version__[^=]*= "\(.*\)"/\1/p' "$dest/__init__.py") into $dest"
