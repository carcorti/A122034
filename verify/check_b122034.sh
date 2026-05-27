#!/usr/bin/env bash
# check_b122034.sh
#
# Format and consistency checks for b122034.txt (OEIS b-file).
# Expected format: 2 columns per data line: n a(n)
#
# Usage:
#   ./check_b122034.sh [path/to/b122034.txt]
#
# If no argument is given, looks for b122034.txt in the current directory.
# Exits 0 if all checks pass, 1 on the first failure.

FILE="${1:-b122034.txt}"

if [[ ! -f "$FILE" ]]; then
    echo "error: file not found: $FILE"
    exit 1
fi

echo "Checking: $FILE"
echo

echo "1) Format check (two non-negative integer columns)"
awk '/^[[:space:]]*$/ { next }
NF != 2 || $1 !~ /^[0-9]+$/ || $2 !~ /^[0-9]+$/ {
    print "bad line", NR, $0; exit 1
} END { print "format OK" }' "$FILE" || exit 1

echo
echo "2) Index check (first column equals data line number)"
awk '/^[[:space:]]*$/ { next }
{ data++; if (data != $1) { print "bad index", NR, $0; exit 1 } }
END { print "index OK" }' "$FILE" || exit 1

echo
echo "3) Strictly increasing p check (second column)"
awk '/^[[:space:]]*$/ { next }
{ data++; if (data > 1 && $2 <= prev) {
    print "not increasing", NR, prev, $2; exit 1 }
  prev = $2
} END { print "strictly increasing OK" }' "$FILE" || exit 1
