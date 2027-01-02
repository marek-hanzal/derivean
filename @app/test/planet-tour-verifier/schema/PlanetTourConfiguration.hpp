#pragma once

#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>

namespace derivean::application::planetTour {

struct PlanetTourConfiguration {
    std::uint64_t planetSeed = planetTourDefaultSeed;
    unsigned surfaceRefinements = planetTourDefaultSurfaceRefinements;
    std::uint32_t tileWidthPixels = planetTourDefaultTileWidthPixels;
    std::uint32_t tileHeightPixels = planetTourDefaultTileHeightPixels;
    std::uint32_t warmupFrameCount = planetTourDefaultWarmupFrameCount;
    std::filesystem::path outputContactSheetPath = ".out/tour/contact_sheet.png";
    std::filesystem::path outputReportPath = ".out/tour/latest.json";
    std::optional<std::filesystem::path> individualTilesDirectoryPath{};
    std::optional<std::filesystem::path> archivePath{};
    bool enableGpuValidation = true;
    bool showHelpAndExit = false;
};

} // namespace derivean::application::planetTour
