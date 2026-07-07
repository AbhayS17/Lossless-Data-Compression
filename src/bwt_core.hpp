// bwt_core.hpp
//
// Core building blocks for the compression pipeline described on the CV:
//   Burrows-Wheeler Transform  ->  Move-to-Front  ->  Huffman coding
//
// This follows the algorithms exactly as named in Burrows & Wheeler's 1994
// SRC report ("A Block-sorting Lossless Data Compression Algorithm"):
//   Algorithm C  - forward BWT (here built via a suffix array, not the
//                  conceptual N x N rotation matrix, since that is O(N^2 log N))
//   Algorithm D  - inverse BWT (the O(N) LF-mapping reconstruction, Section 4.2)
//   Algorithm M  - move-to-front encoding
//   Algorithm W  - move-to-front decoding
//
// Design notes (things worth being able to defend in an interview):
//   1. BWT needs the sorted order of all rotations of the block. Building that
//      naively is O(N^2 log N). Instead we compute a suffix array of the block
//      treated as a CYCLIC string, using the classic prefix-doubling algorithm
//      (rank[i], rank[(i+k) % n]) -> sort -> re-rank, doubling k each round.
//      That's O(N log^2 N) (N log N rounds... actually log N rounds of an
//      O(N log N) sort). It works directly on raw bytes, including embedded
//      0x00 bytes, because we compare *cyclic* rotations, not sentinel-terminated
//      suffixes - no assumption that any byte value is "reserved".
//   2. Because building a full suffix array over the *entire* input is memory-
//      hungry (this implementation uses ~20 bytes/input-byte at peak during
//      sorting) and BWT compression quality plateaus long before that, the
//      file is split into independent blocks (like bzip2 does), default 4 MB.
//      Each block is transformed, MTF-coded and Huffman-coded independently.
//   3. Ties between identical rotations are safe to break arbitrarily (by
//      original index) because identical rotations produce identical "last
//      characters", so no information is lost regardless of tie-break order.

#pragma once
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
#include <queue>
#include <fstream>
#include <stdexcept>

namespace bwtc {

using Bytes = std::vector<uint8_t>;

// ---------------------------------------------------------------------------
// Algorithm C (compression transform), suffix-array accelerated.
// Input: block of N bytes.
// Output: L (the BWT string, N bytes) and I (index of original rotation).
// ---------------------------------------------------------------------------
struct BwtResult {
    Bytes L;
    uint32_t I;
};

// Build suffix array of the CYCLIC rotations of `s` (length n) via
// prefix doubling. Returns SA such that s-rotation-starting-at-SA[0] is
// lexicographically smallest, etc.
inline std::vector<int32_t> cyclic_suffix_array(const uint8_t* s, int n) {
    std::vector<int32_t> sa(n), rank(n), tmp(n);
    for (int i = 0; i < n; i++) { sa[i] = i; rank[i] = s[i]; }

    for (int k = 1; k < n; k <<= 1) {
        auto cmp = [&](int a, int b) {
            if (rank[a] != rank[b]) return rank[a] < rank[b];
            int ra = rank[(a + k) % n];
            int rb = rank[(b + k) % n];
            return ra < rb;
        };
        std::sort(sa.begin(), sa.end(), cmp);

        tmp[sa[0]] = 0;
        for (int i = 1; i < n; i++) {
            tmp[sa[i]] = tmp[sa[i-1]] + (cmp(sa[i-1], sa[i]) ? 1 : 0);
        }
        rank = tmp;
        if (rank[sa[n-1]] == n - 1) break; // all ranks distinct -> fully sorted
    }
    return sa;
}

// Forward BWT of a single block using the cyclic suffix array.
inline BwtResult bwt_transform(const Bytes& block) {
    int n = (int)block.size();
    BwtResult res;
    res.L.resize(n);
    if (n == 0) { res.I = 0; return res; }
    if (n == 1) { res.L[0] = block[0]; res.I = 0; return res; }

    std::vector<int32_t> sa = cyclic_suffix_array(block.data(), n);

    res.I = 0;
    for (int i = 0; i < n; i++) {
        // last char of the rotation starting at sa[i] is the byte just before it (cyclically)
        int last_pos = (sa[i] - 1 + n) % n;
        res.L[i] = block[last_pos];
        if (sa[i] == 0) res.I = (uint32_t)i; // row that equals the original string
    }
    return res;
}

// ---------------------------------------------------------------------------
// Algorithm D (decompression transform) - O(N) LF-mapping reconstruction,
// following the efficient pseudocode in Section 4.2 of the paper exactly.
// ---------------------------------------------------------------------------
inline Bytes inverse_bwt(const Bytes& L, uint32_t I) {
    int n = (int)L.size();
    Bytes S(n);
    if (n == 0) return S;
    if (n == 1) { S[0] = L[0]; return S; }

    const int ALPHA = 256;
    std::vector<int32_t> C(ALPHA, 0);
    std::vector<int32_t> P(n);

    // P[i] = number of occurrences of L[i] in L[0..i-1]; C[ch] ends up = total count of ch
    for (int i = 0; i < n; i++) {
        P[i] = C[L[i]];
        C[L[i]]++;
    }
    // C[ch] -> cumulative count of characters strictly less than ch
    int32_t sum = 0;
    for (int ch = 0; ch < ALPHA; ch++) {
        sum += C[ch];
        C[ch] = sum - C[ch];
    }

    int i = (int)I;
    for (int j = n - 1; j >= 0; j--) {
        S[j] = L[i];
        i = P[i] + C[L[i]];
    }
    return S;
}

// ---------------------------------------------------------------------------
// Algorithm M / W - Move-to-front coding
// ---------------------------------------------------------------------------
inline Bytes mtf_encode(const Bytes& L) {
    uint8_t list[256];
    for (int i = 0; i < 256; i++) list[i] = (uint8_t)i;
    Bytes R(L.size());
    for (size_t idx = 0; idx < L.size(); idx++) {
        uint8_t c = L[idx];
        int pos = 0;
        while (list[pos] != c) pos++;
        R[idx] = (uint8_t)pos;
        for (int k = pos; k > 0; k--) list[k] = list[k-1];
        list[0] = c;
    }
    return R;
}

inline Bytes mtf_decode(const Bytes& R) {
    uint8_t list[256];
    for (int i = 0; i < 256; i++) list[i] = (uint8_t)i;
    Bytes L(R.size());
    for (size_t idx = 0; idx < R.size(); idx++) {
        int pos = R[idx];
        uint8_t c = list[pos];
        L[idx] = c;
        for (int k = pos; k > 0; k--) list[k] = list[k-1];
        list[0] = c;
    }
    return L;
}

// ---------------------------------------------------------------------------
// Order-0 Huffman coding over byte alphabet (used both as the back-end of the
// BWT+MTF pipeline, and standalone as the "Huffman alone" baseline for
// comparison).
// ---------------------------------------------------------------------------
struct HuffNode {
    int freq;
    int ch;     // leaf byte value, -1 if internal
    int left = -1, right = -1;
};

class HuffmanCoder {
public:
    // Build code table from frequencies (256 entries).
    static void build(const int32_t freq[256], std::vector<std::string>& codes) {
        codes.assign(256, "");
        std::vector<HuffNode> nodes;
        using PQI = std::pair<int64_t,int>; // (freq, node index), min-heap
        std::priority_queue<PQI, std::vector<PQI>, std::greater<PQI>> pq;

        for (int c = 0; c < 256; c++) {
            if (freq[c] > 0) {
                nodes.push_back({freq[c], c, -1, -1});
                pq.push({freq[c], (int)nodes.size()-1});
            }
        }
        if (nodes.empty()) return;
        if (nodes.size() == 1) {
            codes[nodes[0].ch] = "0"; // single-symbol edge case
            return;
        }
        while (pq.size() > 1) {
            auto [f1, i1] = pq.top(); pq.pop();
            auto [f2, i2] = pq.top(); pq.pop();
            nodes.push_back({(int)(f1+f2), -1, i1, i2});
            pq.push({f1+f2, (int)nodes.size()-1});
        }
        int root = pq.top().second;
        // DFS assign codes
        std::vector<std::pair<int,std::string>> stack{{root, ""}};
        while (!stack.empty()) {
            auto [idx, code] = stack.back(); stack.pop_back();
            const HuffNode& nd = nodes[idx];
            if (nd.ch != -1) {
                codes[nd.ch] = code.empty() ? "0" : code;
            } else {
                stack.push_back({nd.left, code + "0"});
                stack.push_back({nd.right, code + "1"});
            }
        }
    }
};

// Simple bit writer/reader (MSB-first)
class BitWriter {
public:
    Bytes buf;
    uint8_t cur = 0;
    int nbits = 0;
    void put_bit(int b) {
        cur = (uint8_t)((cur << 1) | (b & 1));
        nbits++;
        if (nbits == 8) { buf.push_back(cur); cur = 0; nbits = 0; }
    }
    void put_bits(const std::string& code) {
        for (char c : code) put_bit(c - '0');
    }
    void flush() {
        if (nbits > 0) {
            cur = (uint8_t)(cur << (8 - nbits));
            buf.push_back(cur);
            cur = 0; nbits = 0;
        }
    }
};

class BitReader {
public:
    const uint8_t* data;
    size_t size;
    size_t byte_pos = 0;
    int bit_pos = 0; // 0..7, MSB first
    BitReader(const uint8_t* d, size_t s) : data(d), size(s) {}
    int get_bit() {
        if (byte_pos >= size) return -1;
        int b = (data[byte_pos] >> (7 - bit_pos)) & 1;
        bit_pos++;
        if (bit_pos == 8) { bit_pos = 0; byte_pos++; }
        return b;
    }
};

// Decode tree structure for Huffman decoding (rebuilt from freq table)
struct DecodeTree {
    std::vector<HuffNode> nodes;
    int root = -1;
    static DecodeTree build(const int32_t freq[256]) {
        DecodeTree dt;
        using PQI = std::pair<int64_t,int>;
        std::priority_queue<PQI, std::vector<PQI>, std::greater<PQI>> pq;
        for (int c = 0; c < 256; c++) {
            if (freq[c] > 0) {
                dt.nodes.push_back({freq[c], c, -1, -1});
                pq.push({freq[c], (int)dt.nodes.size()-1});
            }
        }
        if (dt.nodes.empty()) return dt;
        if (dt.nodes.size() == 1) { dt.root = 0; return dt; }
        while (pq.size() > 1) {
            auto [f1,i1] = pq.top(); pq.pop();
            auto [f2,i2] = pq.top(); pq.pop();
            dt.nodes.push_back({(int)(f1+f2), -1, i1, i2});
            pq.push({f1+f2, (int)dt.nodes.size()-1});
        }
        dt.root = pq.top().second;
        return dt;
    }
};

inline Bytes huffman_encode(const Bytes& data, int32_t freq_out[256], std::vector<uint8_t>& bitstream) {
    int32_t freq[256] = {0};
    for (uint8_t b : data) freq[b]++;
    memcpy(freq_out, freq, sizeof(freq));

    std::vector<std::string> codes;
    HuffmanCoder::build(freq, codes);

    BitWriter bw;
    for (uint8_t b : data) bw.put_bits(codes[b]);
    bw.flush();
    bitstream = bw.buf;
    return bitstream; // (also returned via out-param bitstream)
}

inline Bytes huffman_decode(const uint8_t* bitstream, size_t bitstream_len,
                             const int32_t freq[256], size_t n_symbols) {
    Bytes out;
    out.reserve(n_symbols);
    // Special case: only one distinct symbol appears
    int distinct = 0, only_ch = -1;
    for (int c = 0; c < 256; c++) if (freq[c] > 0) { distinct++; only_ch = c; }
    if (distinct == 0) return out;
    if (distinct == 1) {
        out.assign(n_symbols, (uint8_t)only_ch);
        return out;
    }

    DecodeTree dt = DecodeTree::build(freq);
    BitReader br(bitstream, bitstream_len);
    int node = dt.root;
    while (out.size() < n_symbols) {
        int bit = br.get_bit();
        if (bit < 0) break;
        const HuffNode& nd = dt.nodes[node];
        node = bit ? nd.right : nd.left;
        const HuffNode& next = dt.nodes[node];
        if (next.ch != -1) {
            out.push_back((uint8_t)next.ch);
            node = dt.root;
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// File I/O helpers
// ---------------------------------------------------------------------------
inline Bytes read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    f.seekg(0, std::ios::end);
    std::streamoff sz = f.tellg();
    f.seekg(0, std::ios::beg);
    Bytes buf(sz);
    if (sz > 0) f.read((char*)buf.data(), sz);
    return buf;
}

inline void write_file(const std::string& path, const Bytes& data) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path + " for write");
    if (!data.empty()) f.write((const char*)data.data(), data.size());
}

inline void put_u32(Bytes& b, uint32_t v) {
    b.push_back((uint8_t)(v & 0xFF));
    b.push_back((uint8_t)((v >> 8) & 0xFF));
    b.push_back((uint8_t)((v >> 16) & 0xFF));
    b.push_back((uint8_t)((v >> 24) & 0xFF));
}
inline uint32_t get_u32(const uint8_t* p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

} // namespace bwtc
