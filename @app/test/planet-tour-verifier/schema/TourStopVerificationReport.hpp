#pragma once

#include "planet-tour-verifier/schema/HighDynamicRangeBufferAudit.hpp"
#include "planet-tour-verifier/schema/JoltCollisionProbeReport.hpp"
#include "planet-tour-verifier/schema/ResolvedTourStopPose.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace derivean::application::planetTour {

struct TourStopVerificationReport {
    ResolvedTourStopPose pose{};
    HighDynamicRangeBufferAudit sceneHighDynamicRangeAudit{};
    HighDynamicRangeBufferAudit temporalAntialiasingAudit{};
    HighDynamicRangeBufferAudit bloomMipZeroAudit{};
    JoltCollisionProbeReport joltProbe{};
    std::size_t gpuValidationErrorCount = 0U;
    double scenicMeanSurfaceLuminance = 0.0;
    double stopWallMilliseconds = 0.0;
    bool screenshotCaptured = false;
    bool passed = false;
    std::vector<std::string> failureReasons{};
};

} // namespace derivean::application::planetTour
