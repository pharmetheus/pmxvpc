#!/usr/bin/env bash
# Fail if an R CMD check log contains any WARNING other than the expected
# non-standard licence one ("checking DESCRIPTION meta-information").
# Usage: fail-on-check-warnings.sh <path to 00check.log>
set -uo pipefail

log="${1:?usage: $0 <path to 00check.log>}"

if [ ! -s "$log" ]; then
  echo "::error::R CMD check log not found or empty: $log"
  exit 1
fi

# Every finished check in a log ends with "... OK", "... NOTE", "... WARNING"
# or "... ERROR"; a log without the final status line is a crashed check.
if ! grep -qE '^Status: ' "$log"; then
  echo "::error::$log has no 'Status:' line, so R CMD check did not finish"
  exit 1
fi

unexpected=$(grep -E '^\* checking .* \.\.\. WARNING$' "$log" |
  grep -v 'DESCRIPTION meta-information')

if [ -n "$unexpected" ]; then
  echo "::error::R CMD check produced WARNINGs other than the licence one:"
  echo "$unexpected"
  exit 1
fi

echo "R CMD check: no WARNINGs other than the DESCRIPTION licence one."
