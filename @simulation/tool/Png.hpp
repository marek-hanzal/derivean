#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::tool {

// Uncompressed 8-bit RGB PNG for diagnostic maps; avoids pulling an image library into tools.
bool writePng(const std::string& path, int width, int height, const std::vector<uint8_t>& rgb);

} // namespace derivean::tool
