#!/usr/bin/env bash
# check_a122034.sh
#
# Extended format and arithmetic checks for a122034.txt (OEIS a-file).
# Expected format (12 columns per data line):
#   n a(n) x1 y1 x2 y2 x3 y3 x4 y4 x5 y5
# where p = x_k^2 + y_k^3 for each of the 5 witness pairs.
#
# Usage:
#   ./check_a122034.sh [path/to/a122034.txt]
#
# If no argument is given, looks for a122034.txt in the current directory.
# Exits 0 if all checks pass, 1 on the first failure.

FILE="${1:-a122034.txt}"

if [[ ! -f "$FILE" ]]; then
    echo "error: file not found: $FILE"
    exit 1
fi

echo "Checking: $FILE"

echo
echo "1) Extended format check (header + 12-field data lines)"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  NF != 12 {
    print "bad field count", NR, NF, $0; bad=1; exit 1
  }
  $1 !~ /^[0-9]+$/ || $2 !~ /^[0-9]+$/ {
    print "bad n/p", NR, $0; bad=1; exit 1
  }
  {
    for (i=3; i<=12; i++) {
      if ($i !~ /^[0-9]+$/) {
        print "bad witness field", NR, i, $i; bad=1; exit 1
      }
    }
  }
  END { if (!bad) print "extended format OK" }
' "$FILE" || exit 1

echo
echo "2) Index check (first field equals data line number)"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  { data++; if ($1 != data) {
      print "bad index", NR, "got", $1, "expected", data; bad=1; exit 1 } }
  END { if (!bad) print "index OK" }
' "$FILE" || exit 1

echo
echo "3) Strictly increasing p check"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  { data++; if (data > 1 && $2 <= prev) {
      print "not increasing", NR, prev, $2; bad=1; exit 1 }
    prev = $2 }
  END { if (!bad) print "strictly increasing OK" }
' "$FILE" || exit 1

echo
echo "4) Witness arithmetic check (a^2 + b^3 == p for all 5 pairs)"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  {
    p = $2
    for (k=0; k<5; k++) {
      a = $(3 + 2*k)
      b = $(4 + 2*k)
      v = a*a + b*b*b
      if (v != p) {
        print "bad witness", NR, "p=" p, "a=" a, "b=" b, "got=" v
        bad=1; exit 1
      }
    }
  }
  END { if (!bad) print "witness arithmetic OK" }
' "$FILE" || exit 1

echo
echo "5) Term count"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  { data++ }
  END { print "terms:", data }
' "$FILE"

echo
echo "6) First and last data lines"
awk '
  /^[[:space:]]*$/ { next }
  NR == 1 && /^#/ { next }
  data == 0 { first=$0 }
  { last=$0; data++ }
  END { print "first:", first; print "last: ", last }
' "$FILE"
