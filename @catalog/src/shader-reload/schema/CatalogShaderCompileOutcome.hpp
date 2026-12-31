#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace derivean::catalog {

inline constexpr std::size_t catalogShaderStageCount = 18U;

struct CatalogShaderCompileOutcome {
    bool succeeded = false;
    bool recompiledVertex = false;
    bool recompiledBakeVolume = false;
    bool recompiledRaymarch = false;
    bool recompiledResolveLandform = false;
    bool recompiledResolveColumns = false;
    bool recompiledShadeFragment = false;
    bool recompiledMacroBakeHeightfield = false;
    bool recompiledMacroErodeHeightfield = false;
    bool recompiledMacroBakeOcclusion = false;
    bool recompiledMacroSubdivideQuadtree = false;
    bool recompiledMacroSkyBackdrop = false;
    bool recompiledMacroLandscapeVertex = false;
    bool recompiledMacroLandscapeFragment = false;
    bool recompiledBuildPrismaticColumns = false;
    bool recompiledPrismaticVisibilityVertex = false;
    bool recompiledPrismaticVisibilityFragment = false;
    bool recompiledPrismaticShadowVertex = false;
    bool recompiledPrismaticDepthOnlyFragment = false;
    double elapsedMilliseconds = 0.0;
    std::string diagnosticMessage{};
    std::vector<std::uint8_t> vertexBytecode{};
    std::vector<std::uint8_t> bakeVolumeBytecode{};
    std::vector<std::uint8_t> raymarchBytecode{};
    std::vector<std::uint8_t> resolveLandformBytecode{};
    std::vector<std::uint8_t> resolveColumnsBytecode{};
    std::vector<std::uint8_t> shadeFragmentBytecode{};
    std::vector<std::uint8_t> macroBakeHeightfieldBytecode{};
    std::vector<std::uint8_t> macroErodeHeightfieldBytecode{};
    std::vector<std::uint8_t> macroBakeOcclusionBytecode{};
    std::vector<std::uint8_t> macroSubdivideQuadtreeBytecode{};
    std::vector<std::uint8_t> macroSkyBackdropBytecode{};
    std::vector<std::uint8_t> macroLandscapeVertexBytecode{};
    std::vector<std::uint8_t> macroLandscapeFragmentBytecode{};
    std::vector<std::uint8_t> buildPrismaticColumnsBytecode{};
    std::vector<std::uint8_t> prismaticVisibilityVertexBytecode{};
    std::vector<std::uint8_t> prismaticVisibilityFragmentBytecode{};
    std::vector<std::uint8_t> prismaticShadowVertexBytecode{};
    std::vector<std::uint8_t> prismaticDepthOnlyFragmentBytecode{};
    std::array<bool, catalogShaderStageCount> compiledStageMask{};
    std::array<std::filesystem::file_time_type, catalogShaderStageCount> candidateStageTimestamps{};
};

} // namespace derivean::catalog
