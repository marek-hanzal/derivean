#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::application::catalog {

struct CatalogShaderCompileOutcome {
    bool succeeded = false;
    bool recompiledVertex = false;
    bool recompiledBakeVolume = false;
    bool recompiledRaymarch = false;
    bool recompiledResolveLandform = false;
    bool recompiledShadeFragment = false;
    double elapsedMilliseconds = 0.0;
    std::string diagnosticMessage{};
    std::vector<std::uint8_t> vertexBytecode{};
    std::vector<std::uint8_t> bakeVolumeBytecode{};
    std::vector<std::uint8_t> raymarchBytecode{};
    std::vector<std::uint8_t> resolveLandformBytecode{};
    std::vector<std::uint8_t> shadeFragmentBytecode{};
};

} // namespace derivean::application::catalog
