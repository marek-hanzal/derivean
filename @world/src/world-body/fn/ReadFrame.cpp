#include "world-body/fn/ReadFrame.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/Measure.hpp"
#include <algorithm>

namespace derivean::world {

FrameReading readFrame(const MaterialInventory& inventory, const MaterialRegion& region, const MetricCube& probe) {
    const auto frame = ownerFrame(inventory, region.owners.at(0).owner);
    const auto local = localCube(frame, probe);
    const auto restored = planetCube(frame, local);
    FrameReading reading{
        frame, local, computeVectorLength(subtractVectors(probe.centerMeters, restored.centerMeters)), {}, false};
    const auto center = materialAtPoint(inventory, probe.centerMeters);
    const auto edge = probe.edgeMeters;
    const auto volume = edge * edge * edge;
    if (const auto* key = std::get_if<PartIdentity>(&region.owners.front().owner)) {
        // Independent local query. No spatial index, panel cuts or planetary clipping.
        const auto& layout = inventory.movingParts.at(*key).layout;
        double amount = 0.;
        bool containsCenter = false;
        for (const auto& patch : layout.patches) {
            if (patch.cut) {
                auto cut = *patch.cut;
                for (const auto* fill : {&patch.fill, &patch.other}) {
                    if (regionOf({}, fill, *key) == region) {
                        ContactWindow window;
                        auto basis = bodyFrame(patch.centerInFrameMeters, {});
                        for (unsigned axis = 0; axis < 3; ++axis) {
                            for (double sign : {-1., 1.}) {
                                intersection::restrictWindow(window, {scaleVector(local.axes[axis], sign), edge * .5});
                                const auto delta = subtractVectors(basis.originMeters, local.centerMeters);
                                intersection::restrictWindow(
                                    window,
                                    {scaleVector(basis.axes[axis], sign),
                                     patch.edgeMeters * .5 + sign * computeDotProduct(basis.axes[axis], delta)});
                            }
                        }
                        window.cuts.push_back(positionedCut(cut, basis, local.centerMeters));
                        amount += intersection::windowVolume(window, local);
                        containsCenter |= containsLocalPoint(layout, patch, local.centerMeters) &&
                                          acceptsPoint(window.cuts.front(), {});
                    }
                    cut.inside = !cut.inside;
                }
                continue;
            }
            if (regionOf({}, &patch.fill, *key) != region) {
                continue;
            }
            amount += intersection::cartesianVolume(local, patch.boundsMeters);
            containsCenter |= containsLocalPoint(layout, patch, local.centerMeters);
        }
        reading.sameCenterMaterial = containsCenter == (center == region);
        if (amount > 0. && amount <= volume * (1. + 1.e-9)) {
            reading.localVolumeFraction = amount / volume;
        }
        return reading;
    }
    // A fixed root has curved boundaries in planet space.
    reading.sameCenterMaterial = center == materialAtPoint(inventory, restored.centerMeters);
    const auto sample = sampleMaterial(inventory, {}, restored);
    if (sample) {
        const auto match = std::ranges::find(sample->shares, region, &MaterialShare::region);
        if (match != sample->shares.end()) {
            reading.localVolumeFraction = match->volumeCubicMeters / volume;
        }
    }
    return reading;
}
} // namespace derivean::world
