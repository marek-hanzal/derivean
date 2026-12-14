#include "ClipChecks.hpp"
#include "ContactChecks.hpp"
#include "FieldValidation.hpp"
#include "HomogeneousReadingCost.hpp"
#include "LegacyChecks.hpp"
#include "PeakReading.hpp"
#include "PlanetChecks.hpp"
#include "ProfileChecks.hpp"
#include "RotationReading.hpp"
#include "ShapeChecks.hpp"
#include "ShapeDetail.hpp"
#include "SpatialDisplay.hpp"
#include "adaptive/AdaptiveChecks.hpp"
#include "flux/FluxChecks.hpp"
#include "refinement-control/RefinementChecks.hpp"
#include "remap/RemapChecks.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>

int main() try {
    using namespace derivean::engine::test::spatialAccuracy;
    constexpr std::array checks{checkSpatialProfile,
                                checkSpatialShape,
                                checkSpatialPlanet,
                                checkFieldValidation,
                                checkSpatialClipping,
                                checkSpatialPeakReading,
                                checkSpatialRotationReading,
                                checkSpatialContacts,
                                checkSpatialShapeDetail,
                                checkSpatialLegacy,
                                checkHomogeneousReadingCost,
                                checkSpatialDisplay,
                                checkRemap,
                                checkRefinementFlux,
                                checkAdaptiveExecution,
                                checkRefinementControls};
    std::size_t passed = 0;
    for (const auto check : checks) {
        if (check()) {
            ++passed;
        }
    }
    std::printf("spatial accuracy | %zu/%zu groups passed\n", passed, checks.size());
    return passed == checks.size() ? 0 : 1;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial accuracy failed | %s\n", failure.what());
    return 1;
}
