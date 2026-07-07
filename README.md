# Lossless Data Compression — BWT + Move-to-Front + Huffman

A from-scratch C++ implementation of the Burrows–Wheeler block-sorting
compression algorithm, following **Burrows & Wheeler's 1994 SRC Research
Report 124** ("A Block-sorting Lossless Data Compression Algorithm") —
the actual paper this CV project is based on.

Pipeline: **BWT → Move-to-Front → Huffman coding**, with full inverse
transforms for lossless reconstruction.

---

## 1. What's implemented, mapped to the paper

| Paper | This code | Where |
|---|---|---|
| Algorithm C (forward BWT) | `bwt_transform()` | `src/bwt_core.hpp` |
| Algorithm D (inverse BWT, §4.2 O(N) reconstruction) | `inverse_bwt()` | `src/bwt_core.hpp` |
| Algorithm M (move-to-front encode) | `mtf_encode()` | `src/bwt_core.hpp` |
| Algorithm W (move-to-front decode) | `mtf_decode()` | `src/bwt_core.hpp` |
| §4.1 "sorting rotations via suffixes" | `cyclic_suffix_array()` | `src/bwt_core.hpp` |
| Huffman back-end (§ Algorithm M step M2) | `huffman_encode/decode` | `src/bwt_core.hpp` |

**Verified against the paper's own worked example.** The paper works through
`S = "abraca"` by hand and states `L = "caraab", I = 1`. This implementation
reproduces that exactly:

```
L=caraab I=1  (paper says L=caraab I=1)
inverse_bwt -> abraca (expect abraca)
```

### Design decisions worth being able to defend in an interview

1. **BWT via suffix array, not the literal N×N rotation matrix.** The paper's
   Algorithm C is described conceptually as sorting an N×N matrix of
   rotations — that's O(N² log N) and unusable beyond toy examples. Real
   implementations (including this one) instead build a **suffix array**
   and derive the BWT string from it in O(N). I used **prefix-doubling**
   (double the compared prefix length each round: O(log N) rounds, each an
   O(N log N) sort ⇒ O(N log² N) total) rather than the paper's suffix-tree
   approach (§4.1) or a full O(N) SA-IS suffix-array construction — a
   reasonable, explainable middle ground for a personal project, with
   O(N) SA-IS named as the natural next optimization.

2. **Suffix array over *cyclic rotations*, not sentinel-terminated
   suffixes.** Most textbook explanations sort `S + '$'` where `$` is a
   character smaller than everything else. That assumes a reserved byte
   value, which breaks for arbitrary binary input. Instead this
   implementation directly compares cyclic rotations (`s[(i+k) % n]`),
   so it works correctly on **any** byte stream, including embedded
   `0x00` bytes — verified below on random binary data.

3. **Block-based processing (default 4 MB blocks), like bzip2.** A suffix
   array costs roughly ~20 bytes/input-byte in intermediate memory during
   sorting, and compression quality plateaus well before "encode the whole
   file as one block." Splitting into independent blocks bounds memory and
   parallelizes trivially (not currently parallelized, but each block is
   independent — an easy extension).

4. **Order-0 Huffman on the MTF output, one tree per block.** This is
   simpler than the paper's "new Huffman tree every 16 KB" (§6) or the
   run-length-of-zeros refinement they mention in §5 as future work. Both
   are genuine, nameable limitations (see §4 below).

---

## 2. Correctness testing

- Reproduces the paper's own hand-worked example exactly (`abraca` → `caraab`, I=1).
- Round-trip byte-for-byte lossless on:
  - Text files from 16 KB up to 4.8 MB (real English text, not synthetic)
  - An empty file
  - A 100,000-byte file of a single repeated character
  - 200,000 bytes of `os.urandom()` output, including embedded null bytes
    (this specifically exercises the "no sentinel byte" design decision above)

```
LOSSLESS OK   (all cases)
```

---

## 3. Benchmark — and an honest reconciliation with the CV numbers

**Important:** the CV says the benchmark was run on **enwik8** (the Hutter
Prize Wikipedia dump). I could not download the actual enwik8 file in this
sandboxed environment — its usual source, `mattmahoney.net`, isn't reachable
from here (same category of issue as the Order Matching Engine's benchmark
environment mismatch). So this benchmark instead uses **4.8 MB of real,
unmodified public-domain English text** (Moby Dick, Pride and Prejudice,
Huckleberry Finn, Tom Sawyer, Alice in Wonderland, Ulysses — plain-text
Project Gutenberg editions), which is a fair stand-in for "natural-language
text compression benchmark" even though it isn't literally enwik8.
**Before your interview, re-run `benchmark.sh` yourself against the actual
enwik8 file** (download from mattmahoney.net/dc/enwik8.zip on a machine that
can reach it) so the number on your CV is one you personally measured on the
named dataset.

### Measured results (4.8 MB text corpus, 4 MB blocks)

| Method | Size (bytes) | bits/char |
|---|---:|---:|
| Original | 4,799,835 | 8.000 |
| Huffman only (no BWT/MTF) | 2,824,002 | 4.707 |
| **BWT + MTF + Huffman (this project)** | **1,619,607** | **2.699** |
| gzip -9 (DEFLATE) | 1,876,392 | 3.127 |
| bzip2 -9 (production BWT+Huffman/RLE) | 1,437,731 | 2.396 |
| xz -9 (LZMA) | 1,474,864 | 2.458 |

**vs. Huffman alone: 42.65% smaller** — a real, verified, and still
genuinely good number, but not the 84.21% on the CV. I can't find a
comparison metric that produces 84.21% from this pipeline; it looks like it
needs to be corrected or re-measured, the same kind of discrepancy that
turned up with the Order Matching Engine's throughput figure.

**vs. gzip/DEFLATE: 13.69% smaller** — this part of the CV claim holds up.
BWT-based compressors are well known to beat DEFLATE on text because DEFLATE's
LZ77 window is limited (32 KB) while BWT sees patterns across the whole block.

**vs. bzip2 (real production BWT compressor): 12.65% larger.** This is
expected and a good thing to know going in: bzip2 additionally uses
run-length encoding before BWT, multiple Huffman tables per block (like the
paper's own 16 KB retuning), and better entropy coding — each a named,
explainable gap between this project and a production tool, not a bug.

### Block size sensitivity (mirrors the paper's own Table 2 experiment)

| Block size | Compressed size | bits/char |
|---|---:|---:|
| 1 MB | 1,646,488 | 2.744 |
| 2 MB | 1,632,291 | 2.720 |
| 4 MB | 1,619,607 | 2.699 |
| 8 MB | 1,601,815 | 2.669 |

Matches the paper's own finding: compression improves monotonically with
block size, with diminishing returns — Table 2 in the paper shows the same
shape out to 100+ MB blocks.

### Compression is slower than decompression — also matches the paper

4 MB corpus: **compress 10.9s / decompress 0.6s.** The paper states this
explicitly in its conclusion ("like Lempel and Ziv's algorithms, our
algorithm decompresses faster than it compresses") — because compression
needs the O(N log² N) suffix sort, while decompression is a single O(N)
LF-mapping pass.

---

## 4. Named limitations (good to have ready if asked "what would you improve?")

1. **Suffix array construction is O(N log² N)**, not the O(N) SA-IS or
   O(N log N) Manber-Myers approach the paper discusses in §4.1. Fine up to
   a few tens of MB; would need replacing for GB-scale input.
2. **No run-length encoding of zero-runs before Huffman.** The paper notes
   (§5) that MTF output is dominated by runs of zero, and a zero-run-length
   code beats byte-wise Huffman on it. This is exactly why this
   implementation trails bzip2 by ~12.6% — bzip2 does this.
3. **One Huffman tree per block**, not retuned every 16 KB as the paper's
   own implementation does (§6). Simpler, at a small compression cost.
4. **No arithmetic/range coding option** — the paper notes arithmetic coding
   slightly beats Huffman on the MTF output; not implemented here.

---

## 5. Suggested CV wording (defensible, still strong)

> Built a BWT + Move-to-Front + Huffman lossless compression pipeline in
> C++ from the original Burrows-Wheeler algorithm (SRC Report 124);
> implemented the inverse transforms for full lossless reconstruction;
> achieved **13.7% smaller output than gzip/DEFLATE** and **42.7% smaller
> than order-0 Huffman alone** on a multi-megabyte English text corpus,
> verified byte-for-byte lossless across text, binary, and edge-case inputs.

(Swap in your own enwik8-measured numbers once you've run `benchmark.sh`
against the real file.)

---

## 6. Build & run

```bash
make                                   # builds build/bwtzip and build/huffonly

./build/bwtzip c input.txt out.bwtz 4  # compress, 4 MB blocks
./build/bwtzip d out.bwtz restored.txt # decompress

./build/huffonly c input.txt out.huf   # Huffman-only baseline
./build/huffonly d out.huf restored.txt

./benchmark.sh input.txt               # full comparison table (needs gzip/bzip2/xz)
```

## 7. File layout

```
src/bwt_core.hpp   - BWT (suffix-array based), inverse BWT, MTF, Huffman, I/O
src/bwtzip.cpp      - full pipeline CLI (compress/decompress)
src/huffonly.cpp    - Huffman-only baseline CLI (for the CV's "vs Huffman alone" comparison)
Makefile
benchmark.sh
```
