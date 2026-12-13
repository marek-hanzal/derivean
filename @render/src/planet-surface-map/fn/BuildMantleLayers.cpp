#include "planet-surface-map/fn/BuildMantleLayers.hpp"

#include "mantle-slice/fn/MantleSlice.hpp"
#include "planet-surface-map/constant/MaterialQuantities.hpp"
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
    layer.minimum = std::numeric_limits<double>::infinity();
    layer.maximum = -layer.minimum;
    for (double value : layer.values) {
        if (!std::isfinite(value)) {
            layer.hasUndefinedValues = true;
            continue;
        }
        layer.minimum = std::min(layer.minimum, value);
        layer.maximum = std::max(layer.maximum, value);
        if (value != 0.) {
            smallestMagnitude = std::min(smallestMagnitude, std::abs(value));
        }
    }
    const double extent = surfaceMapScaleBounds(mode, layer.minimum, layer.maximum).second;
    // Reserve the neutral swatch for zero and the adjacent swatches for the smallest signals.
    // Use at least one decade so a nearly constant slice doesn't exaggerate roundoff.
    const double peak = extent > 0. ? std::log10(extent) : 0.;
    const double span = extent > 0. ? std::max(1., peak - std::log10(smallestMagnitude)) : 1.;
    layer.colors.reserve(layer.values.size());
    for (double value : layer.values) {
        if (!std::isfinite(value)) {
            layer.colors.push_back(undefinedSilicateColor);
            continue;
        }
        const double magnitude = value == 0. ? 0. : 1. - .75 * (peak - std::log10(std::abs(value))) / span;
        const double fraction = .5 + std::copysign(.5 * magnitude, value);
        layer.colors.emplace_back(surfaceMapColor(fraction, mode), 1.f);
    }
}

} // namespace

bool buildMantleLayers(PlanetSurfaceMap& slice, const ::derivean::world::WorldGrid& grid,
                       const simulation::planet::MantleFlow& flow, std::span<const engine::VolumeReading> readings) {
    if (!engine::coversMantleGrid(flow, grid)) {
        return false;
    }
    const std::size_t count = grid.totalCellCount;
    if (!slice.hydrostatics || readings.size() != count) {
        return false;
    }
    if (!slice.meltingInterval) {
        return true;
    }
    slice.mantleLayerIndices.resize(count);
    slice.radialVelocity.values.reserve(count);
    slice.mixingHeat.values.reserve(count);
    slice.mixingHeat.durationSeconds = flow.durationSeconds;
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto& point = readings[cell];
        if (!point.material.silicate) {
            if (point.material.state != ::derivean::world::MaterialState::Empty) {
                return false;
            }
            constexpr auto undefined = std::numeric_limits<double>::quiet_NaN();
            slice.radialVelocity.values.push_back(undefined);
            slice.mixingHeat.values.push_back(undefined);
            continue;
        }
        // The displaced owner may differ from the reference interval, even within a single cut.
        const auto layer = point.ownerRadialIndex - grid.transitionIntervals;
        if (layer >= grid.sphericalRadiiMeters.size() - 2) {
            return false;
        }
        slice.mantleLayerIndices[cell] = layer;
        const auto index = layer * count + cell;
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
