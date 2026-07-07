// bwtzip.cpp
//
// CLI front-end for the BWT + MTF + Huffman compressor.
//   ./bwtzip c input output.bwtz [block_size_mb]
//   ./bwtzip d input.bwtz output
//
// File is split into independent blocks (default 4MB) - each block goes
// through Algorithm C (BWT) -> Algorithm M (MTF) -> order-0 Huffman.
// Decompression reverses each block: Huffman decode -> Algorithm W (inverse
// MTF) -> Algorithm D (inverse BWT), then concatenates blocks in order.

#include "bwt_core.hpp"
#include <iostream>
#include <chrono>

using namespace bwtc;
using Clock = std::chrono::high_resolution_clock;

static const char MAGIC[5] = {'B','W','T','Z','1'};

void compress(const std::string& in_path, const std::string& out_path, size_t block_size) {
    Bytes input = read_file(in_path);
    size_t n = input.size();
    size_t num_blocks = (n + block_size - 1) / block_size;
    if (n == 0) num_blocks = 0;

    Bytes out;
    out.insert(out.end(), MAGIC, MAGIC+5);
    put_u32(out, (uint32_t)block_size);
    put_u32(out, (uint32_t)n);           // total original size
    put_u32(out, (uint32_t)num_blocks);

    for (size_t b = 0; b < num_blocks; b++) {
        size_t start = b * block_size;
        size_t len = std::min(block_size, n - start);
        Bytes block(input.begin()+start, input.begin()+start+len);

        BwtResult bres = bwt_transform(block);
        Bytes mtf = mtf_encode(bres.L);

        int32_t freq[256];
        Bytes bitstream;
        huffman_encode(mtf, freq, bitstream);

        put_u32(out, (uint32_t)len);
        put_u32(out, bres.I);
        for (int c = 0; c < 256; c++) put_u32(out, (uint32_t)freq[c]);
        put_u32(out, (uint32_t)bitstream.size());
        out.insert(out.end(), bitstream.begin(), bitstream.end());
    }
    write_file(out_path, out);
}

void decompress(const std::string& in_path, const std::string& out_path) {
    Bytes in = read_file(in_path);
    if (in.size() < 13 || memcmp(in.data(), MAGIC, 5) != 0)
        throw std::runtime_error("bad magic / corrupt file");
    size_t pos = 5;
    uint32_t block_size = get_u32(&in[pos]); pos += 4;
    uint32_t total_size = get_u32(&in[pos]); pos += 4;
    uint32_t num_blocks = get_u32(&in[pos]); pos += 4;
    (void)block_size;

    Bytes result;
    result.reserve(total_size);

    for (uint32_t b = 0; b < num_blocks; b++) {
        uint32_t len = get_u32(&in[pos]); pos += 4;
        uint32_t I = get_u32(&in[pos]); pos += 4;
        int32_t freq[256];
        for (int c = 0; c < 256; c++) { freq[c] = (int32_t)get_u32(&in[pos]); pos += 4; }
        uint32_t bslen = get_u32(&in[pos]); pos += 4;
        const uint8_t* bsptr = in.data() + pos;
        pos += bslen;

        Bytes mtf = huffman_decode(bsptr, bslen, freq, len);
        Bytes L = mtf_decode(mtf);
        Bytes S = inverse_bwt(L, I);
        result.insert(result.end(), S.begin(), S.end());
    }
    write_file(out_path, result);
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage:\n  " << argv[0] << " c <input> <output.bwtz> [block_MB=4]\n"
                  << "  " << argv[0] << " d <input.bwtz> <output>\n";
        return 1;
    }
    std::string mode = argv[1];
    std::string inp = argv[2];
    std::string outp = argv[3];
    try {
        auto t0 = Clock::now();
        if (mode == "c") {
            size_t block_mb = (argc >= 5) ? std::stoul(argv[4]) : 4;
            compress(inp, outp, block_mb * 1024 * 1024);
        } else if (mode == "d") {
            decompress(inp, outp);
        } else {
            std::cerr << "unknown mode " << mode << "\n"; return 1;
        }
        auto t1 = Clock::now();
        double secs = std::chrono::duration<double>(t1-t0).count();
        std::cerr << "done in " << secs << "s\n";
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
