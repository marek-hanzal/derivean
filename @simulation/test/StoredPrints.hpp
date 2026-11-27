#pragma once

#include <cstdint>

// Prints of the tiles test/Fingerprint.cpp checks, per platform: the maths libraries of macOS and
// Windows differ in the last bits, and so do the worlds built on them. Data, rewritten from the
// lines the test prints when a change is meant to move the world.
struct StoredPrint {
    const char* platform;
    const char* world;
    int level;
    int32_t x, z;
    uint64_t print;
};

inline constexpr StoredPrint StoredPrints[] = {
    {"macos", "young", 1, 56, 36, 0x6323058963f1a426ULL},
    {"macos", "young", 2, 906, 584, 0x544f3b75823f9170ULL},
    {"macos", "young", 3, 14504, 9352, 0xb735d49c8639b931ULL},
    {"macos", "young", 4, 232073, 149640, 0xa1841bfd61e54466ULL},
    {"macos", "present", 1, 44, 16, 0xb6c81de9b80304dbULL},
    {"macos", "present", 2, 705, 261, 0x2e71e932c76602b9ULL},
    {"macos", "present", 1, 21, 38, 0xdf4fb42c812e942eULL},
    {"macos", "present", 3, 5474, 9868, 0x02e0f6166d072b87ULL},
    {"windows", "young", 1, 56, 36, 0xe94c91a6e92ccf1fULL},
    {"windows", "young", 2, 906, 584, 0x22e19f4e25079d1aULL},
    {"windows", "young", 3, 14504, 9352, 0x1803042e1246c278ULL},
    {"windows", "young", 4, 232073, 149640, 0x7640367a182213e8ULL},
    {"windows", "present", 1, 44, 16, 0x21cc41f425110b22ULL},
    {"windows", "present", 2, 705, 261, 0x8cf28083f1a7c221ULL},
    {"windows", "present", 1, 21, 38, 0xaea62b2c75ac6c96ULL},
    {"windows", "present", 3, 5474, 9868, 0xa661853910bd8b26ULL},
};
