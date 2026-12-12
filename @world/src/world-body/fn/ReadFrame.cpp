#include "world-body/fn/ReadFrame.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include <algorithm>

namespace derivean::world {

FrameReading readFrame(const MaterialInventory& inventory, const MaterialRegion& region, const MetricCube& probe) {
    const auto frame = ownerFrame(inventory, region.owners.at(0).owner);
    const auto local = localCube(frame, probe);
    const auto restored = planetCube(frame, local);
    FrameReading reading{
        frame, local, computeVectorLength(subtractVectors(probe.centerMeters, restored.centerMeters)), {}, false};
    const auto sample = sampleMaterial(inventory, {}, restored);
    if (sample) {
        reading.sameCenterMaterial =
            materialAtPoint(inventory, probe.centerMeters) == materialAtPoint(inventory, restored.centerMeters);
        const auto match = std::ranges::find(sample->shares, region, &MaterialShare::region);
        const auto edge = probe.edgeMeters;
        if (match != sample->shares.end()) {
            reading.localVolumeFraction = match->volumeCubicMeters / (edge * edge * edge);
        }
    }
    return reading;
}
} // namespace derivean::world
