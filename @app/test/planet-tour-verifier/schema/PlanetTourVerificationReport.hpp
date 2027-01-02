#pragma once

#include "planet-tour-verifier/schema/PlanetTourConfiguration.hpp"
#include "planet-tour-verifier/schema/TourStopVerificationReport.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::application::planetTour {

struct PlanetTourVerificationReport {
    std::uint32_t schemaVersion = 1U;
    std::string verifierName{};
    std::string gitRevision{};
    std::string platformKey{};
    std::string gpuDriverName{};
    std::string planetInitializationMode{};
    bool gpuValidationEnabled = false;
    PlanetTourConfiguration configuration{};
    double startupMilliseconds = 0.0;
    double totalWallMilliseconds = 0.0;
    std::size_t totalHighDynamicRangeNotANumberPixels = 0U;
    std::size_t totalHighDynamicRangeInfinityPixels = 0U;
    std::size_t totalGpuValidationErrorCount = 0U;
    std::size_t totalJoltFallThroughCount = 0U;
    std::vector<std::string> gpuValidationMessages{};
    std::vector<TourStopVerificationReport> stopReports{};
    bool contactSheetWritten = false;
    bool passed = false;
};

} // namespace derivean::application::planetTour
