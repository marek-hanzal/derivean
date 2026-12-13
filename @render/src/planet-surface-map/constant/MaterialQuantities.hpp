#pragma once

#include "planet-surface-map/schema/MaterialQuantity.hpp"

#include <array>

namespace derivean::render::world {

// One list for slice construction, publication, selection and coverage checks.
inline constexpr auto materialQuantities = [] {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    return std::to_array<MaterialQuantity>({
        {Density, &PlanetSurfaceMap::density},
        {SpecificInternalEnergy, &PlanetSurfaceMap::specificInternalEnergy},
        {EnergyDeviation, &PlanetSurfaceMap::energyDeviation},
        {Temperature, &PlanetSurfaceMap::temperature, true},
        {MeltFraction, &PlanetSurfaceMap::meltFraction, true},
    });
}();

inline constexpr glm::vec4 undefinedSilicateColor{0.26f, 0.30f, 0.36f, 1.f};

} // namespace derivean::render::world
