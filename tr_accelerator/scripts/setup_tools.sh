#!/usr/bin/env bash
# Prerequisite check for the tr_accelerator RTL flow.
#
#   scripts/setup_tools.sh [--sim nvc|ghdl]
#
# Required: make, bash and the selected VHDL simulator (nvc default).
# Optional: python3 with numpy (only needed to regenerate the golden vectors).

set -uo pipefail

SIM=nvc
while [[ $# -gt 0 ]]; do
  case "$1" in
    --sim) SIM="$2"; shift ;;
    -h|--help) sed -n '2,8p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
  shift
done

rc=0
check() {
  if command -v "$1" >/dev/null 2>&1; then
    printf '  %-8s found: %s\n' "$1" "$("$1" --version 2>&1 | head -1)"
  else
    printf '  %-8s MISSING (%s)\n' "$1" "$2"
    [[ "$3" == required ]] && rc=1
  fi
}

echo "tr_accelerator tool check"
check make "install GNU make" required
check "$SIM" "install from https://www.nickg.me.uk/nvc/ or https://ghdl.github.io/ghdl/ ; on old distros build nvc from source (needs LLVM, flex, bison, libffi, zlib)" required
check python3 "optional, for 'make vectors'" optional
if command -v python3 >/dev/null 2>&1; then
  python3 -c "import numpy" 2>/dev/null \
    && echo "  numpy    found" \
    || echo "  numpy    MISSING (optional: pip install --user numpy)"
fi
exit $rc
