#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "mantle-slice/fn/MantleSlice.hpp"
#include "planet-surface-map/constant/MaterialQuantities.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline bool isHydrostaticLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::Gravity || mode == Mode::Pressure;
}

[[nodiscard]] inline const MaterialQuantity* materialQuantity(
    engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto found = std::ranges::find(materialQuantities, mode, &MaterialQuantity::mode);
    return found == materialQuantities.end() ? nullptr : &*found;
}

[[nodiscard]] inline bool isSupportLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::ShearStrength || mode == Mode::ShellThickness;
}

[[nodiscard]] inline bool isMaterialLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::Material || mode == Mode::ShearStrength || materialQuantity(mode);
}

[[nodiscard]] inline bool isSilicateLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto* quantity = materialQuantity(mode);
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::ShearStrength ||
           (quantity && quantity->requiresPressure);
}

[[nodiscard]] inline bool isMantleLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::MantleFlow || mode == Mode::MixingHeat;
}

[[nodiscard]] inline bool requiresHydrostaticProfile(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return isHydrostaticLayer(mode) || isSilicateLayer(mode) || isMantleLayer(mode) ||
           mode == engine::camera::OrbitalDiagnosticOverlayMode::ShellThickness;
}

[[nodiscard]] inline bool usesVolumeDepth(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::CellVolume || mode == Mode::Faults || mode == Mode::Plates || mode == Mode::Magma ||
           isMaterialLayer(mode) || isHydrostaticLayer(mode) || isMantleLayer(mode);
}

[[nodiscard]] inline bool isEmptyPlanetSurfaceMapLayer(const PlanetSurfaceMapLayer& layer) noexcept {
    return layer.durationSeconds == 0.0 && layer.values.empty() && layer.colors.empty();
}

[[nodiscard]] inline bool coversPlanetGrid(const PlanetSurfaceMapLayer& layer,
                                           const ::derivean::world::WorldGrid& grid) noexcept {
    return grid.totalCellCount != 0U && layer.values.size() == grid.totalCellCount &&
           layer.colors.size() == grid.totalCellCount;
}

[[nodiscard]] inline const PlanetSurfaceMapLayer* planetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    switch (mode) {
    case Mode::Lava:   // Cumulative fill and the last interval have distinct visual records.
    case Mode::Magma:  // One representative path per column, independent of the probe depth.
    case Mode::Relief: // The surface and the base use independent signed scales.
    case Mode::Plates:
    case Mode::Faults: // Finite traces have no scalar value per cell.
    case Mode::NaturalSurface:
        return nullptr;
    case Mode::SurfaceHeight:
        return map.inventory && map.inventory->grid == map.grid ? &map.surfaceHeight : nullptr;
    case Mode::ShearStrength:
        return &map.shearStrength;
    case Mode::ShellThickness:
        return &map.shellThickness;
    case Mode::CellArea:
        return &map.cellArea;
    case Mode::CellVolume:
        return &map.cellVolume;
    case Mode::Material:
        return &map.material;
    case Mode::MantleFlow:
        return &map.radialVelocity;
    case Mode::MixingHeat:
        return &map.mixingHeat;
    case Mode::Gravity:
        return &map.gravity;
    case Mode::Pressure:
        return &map.pressure;
    case Mode::SolarIrradiance:
        return &map.solarIrradiance;
    case Mode::SolarEnergy:
        return &map.solarEnergy;
    default:
        const auto* quantity = materialQuantity(mode);
        return quantity ? &(map.*quantity->layer) : nullptr;
    }
}

[[nodiscard]] inline bool hasSurfaceInterval(const PlanetSurfaceMap& map) noexcept {
    return map.grid && map.inventory && map.inventory->grid == map.grid && map.mantleFlow &&
           engine::coversMantleGrid(*map.mantleFlow, *map.grid) && coversPlanetGrid(map.surfaceHeight, *map.grid);
}

[[nodiscard]] inline bool hasMagmaPaths(const PlanetSurfaceMap& map) noexcept {
    // An interval without a damaged trace is a measured absence of transport.
    return hasSurfaceInterval(map) && map.mantleFlow->magmaPaths.size() <= map.grid->totalCellCount;
}

[[nodiscard]] inline bool hasLavaSurvey(const PlanetSurfaceMap& map) noexcept {
    return hasSurfaceInterval(map) && map.mantleFlow->faults &&
           map.mantleFlow->faults->markers.size() == map.grid->totalCellCount &&
           map.inventory->magma.lava.size() <= map.grid->totalCellCount;
}

[[nodiscard]] inline bool hasPlateSurvey(const PlanetSurfaceMap& map) noexcept {
    if (!hasSurfaceInterval(map) || !map.mantleFlow->plateSurvey) {
        return false;
    }
    const auto& survey = *map.mantleFlow->plateSurvey;
    return survey.columns.size() == map.grid->totalCellCount && survey.interfaces.size() == 2 * survey.columns.size() &&
           survey.layers.size() == map.mantleFlow->motions->size();
}

[[nodiscard]] inline bool hasRelief(const PlanetSurfaceMap& map) noexcept {
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid || !map.hydrostaticProfile ||
        !coversPlanetGrid(map.surfaceHeight, *map.grid)) {
        return false;
    }
    // Empty offsets denote the undisplaced interface at the reference radius.
    const auto& base = map.inventory->basalDisplacementsMeters;
    return base.size() == map.inventory->surfaceDisplacementsMeters.size() &&
           (base.size() == map.grid->totalCellCount || (base.empty() && !map.mantleFlow)) &&
           (!map.mantleFlow || !map.mantleFlow->plateSurvey || hasPlateSurvey(map));
}

[[nodiscard]] inline bool hasFaultSurvey(const PlanetSurfaceMap& map) noexcept {
    return map.grid && map.inventory && map.inventory->grid == map.grid && map.faultSurvey &&
           map.faultSurvey->tracesByCell.size() == map.grid->totalCellCount &&
           coversPlanetGrid(map.surfaceHeight, *map.grid);
}

[[nodiscard]] inline bool hasHydrostaticLayers(const PlanetSurfaceMap& map) noexcept {
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid || !map.hydrostaticProfile ||
        !map.hydrostatics) {
        return false;
    }
    const auto& selected = map.hydrostatics->selected;
    const auto matches = [](const PlanetSurfaceMapLayer& layer, double value) {
        return layer.values.size() == 1 && layer.colors.size() == 1 && layer.values.front() == value;
    };
    return matches(map.gravity, selected.gravityMetersPerSecondSquared) &&
           matches(map.pressure, selected.pressurePascals);
}

// Only the fixed core and the outermost rock limit the cut. The base moves inside this interval.
[[nodiscard]] inline bool intersectsMantle(const PlanetSurfaceMap& map, double depthMeters) {
    if (!map.grid || map.grid->cellDirections.empty() || map.grid->sphericalRadiiMeters.size() < 3) {
        return false;
    }
    const auto& grid = *map.grid;
    const auto& heights = map.surfaceHeight;
    const double radius = grid.planetRadiusMeters - depthMeters;
    if (!(radius < grid.planetRadiusMeters + heights.maximum)) {
        return false;
    }
    const auto sample = ::derivean::world::sampleVolume(grid, {}, grid.cellDirections.front(), depthMeters);
    if (!sample || sample->address.block == ::derivean::world::centerBlock ||
        sample->address.root[2] < grid.transitionIntervals) {
        return false;
    }
    if (heights.maximum != 0. || engine::mantleLayerIndex(grid, sample->address.root[2])) {
        return true;
    }
    // Within projection roundoff a stationary surface owns the outer interval, but a lowered
    // surface uses its exact radius. Only this narrow tie needs a search, once per cut.
    const auto containsRock = [&](double shift) {
        return shift < 0. && radius < grid.planetRadiusMeters + shift;
    };
    return heights.minimum < 0. && std::ranges::any_of(heights.values, containsRock);
}

[[nodiscard]] inline bool hasMantleLayers(const PlanetSurfaceMap& map) noexcept {
    return map.grid && map.mantleFlow && engine::coversMantleGrid(*map.mantleFlow, *map.grid) &&
           hasHydrostaticLayers(map) && map.meltingInterval &&
           map.mantleLayerIndices.size() == map.grid->totalCellCount &&
           map.mixingHeat.durationSeconds == map.mantleFlow->durationSeconds &&
           coversPlanetGrid(map.radialVelocity, *map.grid) && coversPlanetGrid(map.mixingHeat, *map.grid);
}

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy &&
        (!std::isfinite(map.solarEnergy.durationSeconds) || map.solarEnergy.durationSeconds <= 0.0)) {
        return nullptr;
    }
    const auto* layer = planetSurfaceMapLayer(map, mode);
    if (!layer || !map.grid || map.grid->totalCellCount == 0U) {
        return nullptr;
    }
    if (isMantleLayer(mode)) {
        return hasMantleLayers(map) ? layer : nullptr;
    }
    if (requiresHydrostaticProfile(mode) && !hasHydrostaticLayers(map)) {
        return nullptr;
    }
    return isHydrostaticLayer(mode) || coversPlanetGrid(*layer, *map.grid) ? layer : nullptr;
}

// Crossing a mantle boundary from the depth controls keeps the controls and shows what occupies the new slice.
[[nodiscard]] inline engine::camera::OrbitalDiagnosticOverlayMode availableDepthLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if ((mode == Mode::Faults && !hasFaultSurvey(map)) || (mode == Mode::Plates && !hasPlateSurvey(map)) ||
        (mode == Mode::Relief && !hasRelief(map)) || (mode == Mode::Magma && !hasMagmaPaths(map)) ||
        (mode == Mode::Lava && !hasLavaSurvey(map))) {
        return engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    }
    return isMantleLayer(mode) && !hasMantleLayers(map) ? engine::camera::OrbitalDiagnosticOverlayMode::Material : mode;
}

} // namespace derivean::render::world
