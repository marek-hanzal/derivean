#include "planet-support-map/fn/PrepareSupportLayer.hpp"

#include "planet-surface-map/fn/BuildMaterialLayers.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::render::world {
namespace {

using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

std::optional<double> measuredValue(double value) {
    return std::isfinite(value) && value >= 0. ? std::optional{value} : std::nullopt;
}

} // namespace

std::optional<simulation::planet::SilicateStrength> readMapStrength(const PlanetSurfaceMap& map, std::size_t cell) {
    if (!hasHydrostaticLayers(map) || cell >= map.grid->totalCellCount) {
        return std::nullopt;
    }
    // A thermal mean across owners does not resolve mechanical contacts.
    const auto reading = readMapMaterial(map, cell);
    if (reading.state != ::derivean::world::MaterialState::Single || !reading.silicate) {
        return std::nullopt;
    }
    return simulation::planet::silicateStrength(*reading.silicate, map.hydrostatics->selected.pressurePascals);
}

std::optional<double> readShearStrengthPascals(const PlanetSurfaceMap& map, std::size_t cell) {
    if (cell < map.shearStrength.values.size() && hasHydrostaticLayers(map) && cell < map.grid->totalCellCount) {
        return measuredValue(map.shearStrength.values[cell]);
    }
    const auto strength = readMapStrength(map, cell);
    return strength ? measuredValue(strength->retainedShearStrengthPascals) : std::nullopt;
}

std::optional<double> readShellThicknessMeters(const PlanetSurfaceMap& map, std::size_t cell) {
    if (!hasHydrostaticLayers(map) || cell >= map.grid->totalCellCount) {
        return std::nullopt;
    }
    if (cell < map.shellThickness.values.size()) {
        return measuredValue(map.shellThickness.values[cell]);
    }
    const auto thickness = simulation::planet::shellThicknessMeters(*map.inventory, *map.hydrostaticProfile,
                                                                    static_cast<std::uint32_t>(cell));
    return thickness ? measuredValue(*thickness) : std::nullopt;
}

bool prepareSupportLayer(PlanetSurfaceMap& map, Mode mode) {
    if (!isSupportLayer(mode)) {
        return true;
    }
    if (!hasHydrostaticLayers(map) || map.grid->totalCellCount == 0) {
        return false;
    }
    auto& destination = mode == Mode::ShearStrength ? map.shearStrength : map.shellThickness;
    if (!isEmptyPlanetSurfaceMapLayer(destination)) {
        return coversPlanetGrid(destination, *map.grid);
    }

    PlanetSurfaceMapLayer layer;
    const auto count = map.grid->totalCellCount;
    if (mode == Mode::ShearStrength) {
        layer.values.reserve(count);
        for (std::size_t cell = 0; cell < count; ++cell) {
            layer.values.push_back(
                readShearStrengthPascals(map, cell).value_or(std::numeric_limits<double>::quiet_NaN()));
        }
    } else {
        auto thickness = simulation::planet::shellThicknessesMeters(*map.inventory, *map.hydrostaticProfile);
        if (!thickness || thickness->size() != count || !std::ranges::all_of(*thickness, [](double value) {
                return measuredValue(value).has_value();
            })) {
            return false;
        }
        layer.values = std::move(*thickness);
    }
    colorMaterialQuantity(layer, mode);
    destination = std::move(layer);
    return true;
}

} // namespace derivean::render::world
