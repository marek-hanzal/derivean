#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace derivean::application::catalog {

inline constexpr std::size_t catalogShaderStageCount = 6U;

struct CatalogShaderCompileOutcome {
    bool succeeded = false;
    bool recompiledVertex = false;
    bool recompiledBakeVolume = false;
    bool recompiledRaymarch = false;
    bool recompiledResolveLandform = false;
    bool recompiledResolveColumns = false;
    bool recompiledShadeFragment = false;
    double elapsedMilliseconds = 0.0;
    std::string diagnosticMessage{};
    std::vector<std::uint8_t> vertexBytecode{};
    std::vector<std::uint8_t> bakeVolumeBytecode{};
    std::vector<std::uint8_t> raymarchBytecode{};
    std::vector<std::uint8_t> resolveLandformBytecode{};
    std::vector<std::uint8_t> resolveColumnsBytecode{};
    std::vector<std::uint8_t> shadeFragmentBytecode{};
    std::array<bool, catalogShaderStageCount> compiledStageMask{};
    std::array<std::filesystem::file_time_type, catalogShaderStageCount> candidateStageTimestamps{};
};

} // namespace derivean::application::catalog
