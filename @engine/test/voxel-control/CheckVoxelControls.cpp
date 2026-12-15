#include "CheckVoxelControls.hpp"
#include "terrain-stream/CheckFlightRegions.hpp"
#include "terrain-stream/CheckTerrainStream.hpp"
#include <array>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::engine::test::voxelControl {
bool checkVoxelControls() {
    const std::array controls{std::pair{"projection and signed coordinates", checkProjection},
                              std::pair{"layers, seams and exposure", checkLayers},
                              std::pair{"local volume contacts", checkVolumeContacts},
                              std::pair{"shallow exposure and region seams", checkCropBoundaries},
                              std::pair{"disconnected neighbouring plate", checkDisconnectedPlate},
                              std::pair{"slope, passage and liquid selection", checkCollisions},
                              std::pair{"S10f flight clearance and first visible surface", checkFlightSafety},
                              std::pair{"revision replacement", checkRevisionReplacement},
                              std::pair{"flight region priority and cancellation", checkFlightRegions},
                              std::pair{"flight coverage and restoration", checkTerrainStream}};
    bool passed = true;
    for (const auto& [description, check] : controls) {
        try {
            check();
            std::printf("S09b | %s PASS\n", description);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "S09b | %s FAIL | %s\n", description, failure.what());
            passed = false;
        }
    }
    return passed;
}
} // namespace derivean::engine::test::voxelControl
