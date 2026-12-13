#include "planet-surface-map/fn/BuildMantleLayers.hpp"

#include "mantle-slice/fn/MantleSlice.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::world {
namespace {

using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

void colorMantleLayer(PlanetSurfaceMapLayer& layer, Mode mode) {
    double smallestMagnitude = std::numeric_limits<double>::infinity();
    layer.minimum = layer.maximum = layer.values.front();
    for (double value : layer.values) {
        layer.minimum = std::min(layer.minimum, value);
        layer.maximum = std::max(layer.maximum, value);
        if (value != 0.) {
            smallestMagnitude = std::min(smallestMagnitude, std::abs(value));
        }
    }
    const double extent = surfaceMapScaleBounds(mode, layer.minimum, layer.maximum).second;
    if (extent == 0.) {
        layer.colors.assign(layer.values.size(), glm::vec4(surfaceMapColor(.5, mode), 1.f));
        return;
    }
    // Reserve the neutral swatch for zero and the adjacent swatches for the smallest signals.
    // Use at least one decade so a nearly constant slice doesn't exaggerate roundoff.
    const double peak = std::log10(extent);
    const double span = std::max(1., peak - std::log10(smallestMagnitude));
    layer.colors.reserve(layer.values.size());
    for (double value : layer.values) {
        const double magnitude = value == 0. ? 0. : 1. - .75 * (peak - std::log10(std::abs(value))) / span;
        const double fraction = .5 + std::copysign(.5 * magnitude, value);
        layer.colors.emplace_back(surfaceMapColor(fraction, mode), 1.f);
    }
}

} // namespace

bool buildMantleLayers(PlanetSurfaceMap& slice, const ::derivean::world::WorldGrid& grid,
                       const simulation::planet::MantleFlow& flow, double depthMeters) {
    if (!engine::coversMantleGrid(flow, grid)) {
        return false;
    }
    const auto offset = engine::mantleLayerOffset(grid, depthMeters);
    if (!offset) {
        return true;
    }
    // One flow entry represents a full silicate base volume. Do not color an uncovered sample.
    if (!slice.hydrostatics || !slice.meltingInterval || slice.temperature.hasUndefinedValues) {
        return false;
    }
    const auto count = grid.totalCellCount;
    slice.radialVelocity.values.reserve(count);
    slice.mixingHeat.values.reserve(count);
    slice.mixingHeat.durationSeconds = flow.durationSeconds;
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto index = *offset + cell;
        const auto& velocity = (*flow.motions)[index].velocityMetersPerSecond;
        const auto radial = ::derivean::world::computeDotProduct(velocity, grid.cellDirections[cell]);
        const auto heat = engine::mixingHeatGainJoules(flow, count, index);
        if (!heat || !std::isfinite(radial)) {
            return false;
        }
        slice.radialVelocity.values.push_back(radial);
        slice.mixingHeat.values.push_back(*heat);
    }
    colorMantleLayer(slice.radialVelocity, Mode::MantleFlow);
    colorMantleLayer(slice.mixingHeat, Mode::MixingHeat);
    return true;
}

} // namespace derivean::render::world
