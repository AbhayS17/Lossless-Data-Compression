#!/usr/bin/env bash
# Reproduces the benchmark table in README.md.
# Usage: ./benchmark.sh <file_to_test>
set -e
F="${1:?usage: benchmark.sh <file>}"
ORIG=$(wc -c < "$F")

make -s

./build/bwtzip c "$F" /tmp/bench.bwtz 4 2>/tmp/t_c.log
./build/bwtzip d /tmp/bench.bwtz /tmp/bench.out 2>/tmp/t_d.log
cmp -s "$F" /tmp/bench.out && LOSSLESS="OK" || LOSSLESS="FAILED"
OURS=$(wc -c < /tmp/bench.bwtz)

./build/huffonly c "$F" /tmp/bench.huf
HUFF=$(wc -c < /tmp/bench.huf)

gzip -9 -c "$F" > /tmp/bench.gz;   GZ=$(wc -c < /tmp/bench.gz)
bzip2 -9 -c "$F" > /tmp/bench.bz2; BZ=$(wc -c < /tmp/bench.bz2)
xz -9 -c "$F" > /tmp/bench.xz;     XZ=$(wc -c < /tmp/bench.xz)

echo "File: $F   (original size: $ORIG bytes)"
echo "Lossless round-trip: $LOSSLESS"
echo
printf "%-22s %12s %10s\n" "Method" "Size(bytes)" "bits/char"
printf "%-22s %12s %10s\n" "Huffman only"        "$HUFF" "$(echo "scale=3;$HUFF*8/$ORIG"|bc)"
printf "%-22s %12s %10s\n" "BWT+MTF+Huffman(ours)" "$OURS" "$(echo "scale=3;$OURS*8/$ORIG"|bc)"
printf "%-22s %12s %10s\n" "gzip -9 (DEFLATE)"    "$GZ"   "$(echo "scale=3;$GZ*8/$ORIG"|bc)"
printf "%-22s %12s %10s\n" "bzip2 -9"             "$BZ"   "$(echo "scale=3;$BZ*8/$ORIG"|bc)"
printf "%-22s %12s %10s\n" "xz -9"                "$XZ"   "$(echo "scale=3;$XZ*8/$ORIG"|bc)"
echo
echo "ours vs Huffman-only: $(echo "scale=2;($HUFF-$OURS)/$HUFF*100"|bc)% smaller"
echo "ours vs gzip:         $(echo "scale=2;($GZ-$OURS)/$GZ*100"|bc)% smaller"
