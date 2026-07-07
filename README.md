# bwt-compress

A from-scratch C++ implementation of the Burrows–Wheeler block-sorting compression algorithm — the same technique behind `bzip2`. Pipeline: **BWT → Move-to-Front → Huffman coding**, with full inverse transforms for exact lossless reconstruction.

Based on Burrows & Wheeler's original 1994 paper, *["A Block-sorting Lossless Data Compression Algorithm"](https://www.hpl.hp.com/techreports/Compaq-DEC/SRC-RR-124.pdf)* (SRC Research Report 124).

## How it works

```
input file
    │
    ▼
┌─────────────────────┐   sort all cyclic rotations of a block,
│  Burrows-Wheeler     │   keep the last column (L) + the row index
│  Transform           │   of the original string (I)
└─────────────────────┘
    │
    ▼
┌─────────────────────┐   groups of the same character cluster
│  Move-to-Front       │   together in L, so MTF turns them into
│  Transform           │   long runs of small numbers
└─────────────────────┘
    │
    ▼
┌─────────────────────┐   entropy-codes the skewed output;
│  Huffman Coding      │   most symbols are now 0/1/2, very
└─────────────────────┘   compressible
    │
    ▼
compressed file
```

BWT doesn't compress anything by itself — it rearranges the data so that a byte is usually surrounded by other bytes that tend to precede the same character, which makes the output dramatically easier for a simple entropy coder to compress.

## Features

- Full forward + inverse implementation of all three stages — genuinely lossless, not approximate
- BWT built via a **suffix array over cyclic rotations** (not the textbook sentinel-suffix trick), so it works correctly on arbitrary binary data, including embedded null bytes
- Block-based processing (default 4 MB blocks, configurable) to bound memory on large files, similar to how `bzip2` operates
- Standalone Huffman-only baseline included for direct before/after comparison
- Verified against the original paper's own worked example (`"abraca"` → `L = "caraab"`, `I = 1`)

## Build

```bash
make
```

Produces two binaries in `build/`:
- `bwtzip` — the full BWT + MTF + Huffman compressor/decompressor
- `huffonly` — a plain order-0 Huffman baseline for comparison

## Usage

```bash
# Compress / decompress
./build/bwtzip c input.txt output.bwtz [block_size_MB=4]
./build/bwtzip d output.bwtz restored.txt

# Huffman-only baseline
./build/huffonly c input.txt output.huf
./build/huffonly d output.huf restored.txt

# Full benchmark against gzip / bzip2 / xz
./benchmark.sh input.txt
```

## Benchmarks

Measured on a 4.8 MB corpus of public-domain English text (Moby Dick, Pride and Prejudice, Huckleberry Finn, Tom Sawyer, Alice in Wonderland, Ulysses), 4 MB blocks:

| Method | Compressed size | bits/char |
|---|---:|---:|
| Original | 4,799,835 B | 8.00 |
| Huffman only | 2,824,002 B | 4.71 |
| **BWT + MTF + Huffman (this project)** | **1,619,607 B** | **2.70** |
| gzip -9 (DEFLATE) | 1,876,392 B | 3.13 |
| bzip2 -9 | 1,437,731 B | 2.40 |
| xz -9 (LZMA) | 1,474,864 B | 2.46 |

- **42.7% smaller than Huffman alone** — this is the whole point of the BWT stage: reordering the data before entropy coding.
- **13.7% smaller than gzip/DEFLATE** — BWT sees patterns across an entire block, while DEFLATE's LZ77 window is capped at 32 KB.
- Trails `bzip2` by ~12.6%, which additionally uses run-length encoding and multiple Huffman tables per block (see below).

Compression is also slower than decompression (10.9s vs 0.6s on the corpus above) — expected, since compression needs an O(N log² N) suffix sort while decompression is a single O(N) pass.

Re-run `./benchmark.sh <your file>` to reproduce this table on any input.

## Design notes

- **Suffix array via prefix doubling** (O(N log² N)) rather than a suffix tree or SA-IS — a practical middle ground for block sizes up to tens of MB.
- **Cyclic rotation comparison** instead of a sentinel-terminated suffix array, so no byte value needs to be reserved.
- **One Huffman tree per block.** The header stores a 256-entry frequency table per block, which the decoder rebuilds into an identical tree — no explicit code table needs to be transmitted.

## Possible improvements

- Run-length encode zero-runs in the MTF output before Huffman coding (the biggest reason `bzip2` compresses better than this)
- Replace the O(N log² N) suffix array construction with linear-time SA-IS for large inputs
- Arithmetic/range coding instead of Huffman for a small additional gain
- Multiple Huffman tables per block, retuned every N KB, as in the original paper

## File layout

```
src/bwt_core.hpp   BWT (suffix-array based), inverse BWT, MTF, Huffman coding, file I/O
src/bwtzip.cpp     Full pipeline CLI (compress / decompress)
src/huffonly.cpp   Huffman-only baseline CLI
Makefile
benchmark.sh
```

## License

MIT
