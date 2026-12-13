#include "planet-surface-map/fn/BuildMaterialLayers.hpp"

#include "planet-surface-map/fn/SurfaceMapPalette.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::world {
namespace {

using State = ::derivean::world::MaterialState;
using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

// Colors follow identity, independent of the catalog order and local block codes.
glm::vec4 materialColor(const engine::MaterialReading& reading) {
    switch (reading.state) {
    case State::Empty:
        return {0.10f, 0.15f, 0.22f, 1.f};
    case State::Unavailable:
        return {0.76f, 0.40f, 0.81f, 1.f};
    case State::Separate:
        return {0.55f, 0.55f, 0.55f, 1.f};
    case State::Mixture:
        return {0.93f, 0.79f, 0.29f, 1.f};
    case State::Single:
        if (reading.identity->name == "metal") {
            return {0.94f, 0.47f, 0.21f, 1.f};
        }
        if (reading.identity->name == "silicate") {
            return {0.18f, 0.69f, 0.66f, 1.f};
        }
        return {0.51f, 0.64f, 0.83f, 1.f};
    }
    return {};
}

void addMaterial(PlanetSurfaceMap& slice, const engine::MaterialReading& reading) {
    auto& legend = slice.materialLegend;
    const auto found = std::ranges::find_if(legend, [&](const MaterialSwatch& swatch) {
        return swatch.state == reading.state && swatch.identity == reading.identity;
    });
    const auto index = static_cast<std::size_t>(found - legend.begin());
    if (found == legend.end()) {
        legend.push_back({reading.state, reading.identity, materialColor(reading),
                          reading.specificEnergyDeviationJoulesPerKilogram.has_value()});
    }
    slice.material.values.push_back(static_cast<double>(index));
    slice.material.colors.push_back(legend[index].color);
}

void colorQuantity(PlanetSurfaceMapLayer& layer, Mode mode, const PlanetSurfaceMap& slice) {
    layer.minimum = std::numeric_limits<double>::infinity();
    layer.maximum = -layer.minimum;
    for (double value : layer.values) {
        if (std::isfinite(value)) {
            layer.minimum = std::min(layer.minimum, value);
            layer.maximum = std::max(layer.maximum, value);
        }
    }
    if (!std::isfinite(layer.minimum)) {
        layer.minimum = layer.maximum = std::numeric_limits<double>::quiet_NaN();
    }
    const auto [lower, upper] = surfaceMapScaleBounds(mode, layer.minimum, layer.maximum);
    layer.colors.reserve(layer.values.size());
    for (std::size_t cell = 0; cell < layer.values.size(); ++cell) {
        const double value = layer.values[cell];
        // An explicitly empty volume has zero density and no specific energy.
        if (!std::isfinite(value) || (mode == Mode::Density && value == 0.)) {
            layer.colors.push_back(slice.material.colors[cell]);
        } else {
            layer.colors.emplace_back(surfaceMapColor((value - lower) / (upper - lower), mode), 1.f);
        }
    }
}

} // namespace

void buildMaterialLayers(PlanetSurfaceMap& slice, std::span<const engine::VolumeReading> readings) {
    slice.material.values.reserve(readings.size());
    slice.material.colors.reserve(readings.size());
    slice.density.values.reserve(readings.size());
    slice.specificInternalEnergy.values.reserve(readings.size());
    slice.energyDeviation.values.reserve(readings.size());
    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
    for (const auto& point : readings) {
        addMaterial(slice, point.material);
        slice.density.values.push_back(point.material.densityKilogramsPerCubicMeter.value_or(undefined));
        slice.specificInternalEnergy.values.push_back(
            point.material.specificInternalEnergyJoulesPerKilogram.value_or(undefined));
        slice.energyDeviation.values.push_back(
            point.material.specificEnergyDeviationJoulesPerKilogram.value_or(undefined));
    }
    colorQuantity(slice.density, Mode::Density, slice);
    colorQuantity(slice.specificInternalEnergy, Mode::SpecificInternalEnergy, slice);
    colorQuantity(slice.energyDeviation, Mode::EnergyDeviation, slice);
}

} // namespace derivean::render::world
