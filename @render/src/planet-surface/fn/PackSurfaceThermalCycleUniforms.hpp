#pragma once

#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleState.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Packs CPU-authoritative Day-Time seasonal & diurnal thermal state into PlanetSurfaceDrawOptions uniforms shared
// identically across @app and @sandbox without code duplication.
inline void applySurfaceThermalCycleToDrawOptions(
    PlanetSurfaceDrawOptions& options, const engine::surfaceThermalCycle::SurfaceThermalCycleState& thermalCycle,
    bool active) noexcept {
    if (!active) {
        options.surfaceThermalCycleOffsetsKelvin = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
        options.surfaceThermalCycleCryosphere = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
        return;
    }
    options.surfaceThermalCycleOffsetsKelvin = glm::vec4{
        static_cast<float>(thermalCycle.seasonalTemperatureOffsetKelvin),
        static_cast<float>(thermalCycle.diurnalTemperatureOffsetKelvin + thermalCycle.eclipseTemperatureOffsetKelvin),
        static_cast<float>(thermalCycle.fluidSeasonalTemperatureOffsetKelvin),
        static_cast<float>(thermalCycle.fluidDiurnalTemperatureOffsetKelvin),
    };
    options.surfaceThermalCycleCryosphere = glm::vec4{
        static_cast<float>(thermalCycle.seasonalCryosphereMoistureSupply),
        static_cast<float>(thermalCycle.surfaceFrostPotential),
        static_cast<float>(thermalCycle.precipitationSolidFraction),
        1.0f,
    };
}

} // namespace derivean::render::world
