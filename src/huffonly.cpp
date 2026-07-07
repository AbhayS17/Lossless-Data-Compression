// huffonly.cpp
// Plain order-0 Huffman compressor/decompressor, no BWT/MTF stage.
// Used purely as the "Huffman alone" baseline referenced in the CV claim
// ("84.21% better compression ratio than Huffman alone").
//   ./huffonly c input output.huf
//   ./huffonly d input.huf output

#include "bwt_core.hpp"
#include <iostream>

using namespace bwtc;
static const char MAGIC[5] = {'H','U','F','F','1'};

void compress(const std::string& in_path, const std::string& out_path) {
    Bytes input = read_file(in_path);
    int32_t freq[256];
    Bytes bitstream;
    huffman_encode(input, freq, bitstream);

    Bytes out;
    out.insert(out.end(), MAGIC, MAGIC+5);
    put_u32(out, (uint32_t)input.size());
    for (int c = 0; c < 256; c++) put_u32(out, (uint32_t)freq[c]);
    put_u32(out, (uint32_t)bitstream.size());
    out.insert(out.end(), bitstream.begin(), bitstream.end());
    write_file(out_path, out);
}

void decompress(const std::string& in_path, const std::string& out_path) {
    Bytes in = read_file(in_path);
    if (in.size() < 5 || memcmp(in.data(), MAGIC, 5) != 0)
        throw std::runtime_error("bad magic");
    size_t pos = 5;
    uint32_t n = get_u32(&in[pos]); pos += 4;
    int32_t freq[256];
    for (int c = 0; c < 256; c++) { freq[c] = (int32_t)get_u32(&in[pos]); pos += 4; }
    uint32_t bslen = get_u32(&in[pos]); pos += 4;
    Bytes result = huffman_decode(in.data()+pos, bslen, freq, n);
    write_file(out_path, result);
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage:\n  " << argv[0] << " c <input> <output.huf>\n"
                  << "  " << argv[0] << " d <input.huf> <output>\n";
        return 1;
    }
    std::string mode = argv[1], inp = argv[2], outp = argv[3];
    try {
        if (mode == "c") compress(inp, outp);
        else if (mode == "d") decompress(inp, outp);
        else { std::cerr << "unknown mode\n"; return 1; }
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n"; return 1;
    }
    return 0;
}
