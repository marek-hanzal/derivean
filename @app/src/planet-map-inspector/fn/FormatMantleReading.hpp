#pragma once

#include "mantle-slice/fn/MantleSlice.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

inline std::string formatSignedMantleValue(double value, const char* unit) {
    return value == 0. ? std::format("0 {}", unit) : std::format("{:+.3g} {}", value, unit);
}

inline std::string formatMantleCell(engine::camera::OrbitalDiagnosticOverlayMode mode, std::size_t cell, double value) {
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::MixingHeat) {
        return std::format("Cell {} · {}", cell, formatSignedMantleValue(value, "J"));
    }
    const auto* direction = value > 0. ? "up" : value < 0. ? "down" : "radial";
    return std::format("Cell {} · {} {}", cell, formatSignedMantleValue(value, "m/s"), direction);
}

inline std::string formatMantleReading(const render::world::PlanetSurfaceMap& map,
                                       engine::camera::OrbitalDiagnosticOverlayMode mode, std::size_t cell) {
    if (!map.grid || !map.mantleFlow || cell >= map.grid->totalCellCount) {
        return {};
    }
    const auto duration = map.mantleFlow->durationSeconds;
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::MixingHeat) {
        return std::format("Heat from unresolved mixing over {:.6g} s<br/>Blue · loss &nbsp; Red · gain", duration);
    }
    const auto offset = engine::mantleLayerOffset(*map.grid, map.volumeDepthMeters);
    if (!offset) {
        return {};
    }
    const auto& velocity = map.mantleFlow->motions->at(*offset + cell).velocityMetersPerSecond;
    const auto speed = std::hypot(velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ);
    world::Vector3Double east, north;
    world::computeGeographicEastNorthTangents(map.grid->cellDirections[cell], east, north);
    const auto component = [&](const world::Vector3Double& tangent) {
        const double value = world::computeDotProduct(velocity, tangent);
        return value == 0. ? std::string("0") : std::format("{:+.3g}", value);
    };
    return std::format(
        "Speed {:.3g} · East {} · North {} m/s<br/>Calculated at start of {:.6g} s interval · No rock moved", speed,
        component(east), component(north), duration);
}

} // namespace derivean::application::ui
