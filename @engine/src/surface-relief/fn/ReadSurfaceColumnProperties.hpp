#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceColumnProperties {
    double elevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double surfaceThermalEmissivity = 0.94;
    double pressureGigapascals = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double ironFraction = 0.0;
    double liquidFraction = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    glm::vec3 matteAlbedoRgb{0.085f, 0.082f, 0.080f};
};

[[nodiscard]] inline bool hasValidSurfaceSnapshot(const planetRun::Snapshot& snapshot) noexcept {
    const auto* columns = snapshot.columns();
    return columns != nullptr && columns->grid != nullptr && columns->columnCount() > 0U;
}

[[nodiscard]] inline SurfaceColumnProperties readSurfaceColumnProperties(const planetRun::Snapshot& snapshot,
                                                                         std::uint32_t columnIndex) noexcept {
    SurfaceColumnProperties properties{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || columnIndex >= columns->columnCount()) {
        return properties;
    }

    const auto bulk = simulation::planetColumns::computeColumnCrustBulkProperties(*columns, columnIndex);
    const double felsicFraction = bulk.felsicSilicateFraction;
    const double ironFraction = bulk.ironMassFraction;

    const auto& basalt = simulation::thermodynamics::basaltEquationOfState;
    const auto& felsic = simulation::thermodynamics::felsicEquationOfState;
    const auto& iron = simulation::thermodynamics::ironEquationOfState;
    const double basaltMassFraction = std::max(0.0, 1.0 - bulk.felsicMassFraction - bulk.ironMassFraction);
    const glm::vec3 basaltAlbedo{static_cast<float>(basalt.matteAlbedoRed), static_cast<float>(basalt.matteAlbedoGreen),
                                 static_cast<float>(basalt.matteAlbedoBlue)};
    const glm::vec3 felsicAlbedo{static_cast<float>(felsic.matteAlbedoRed), static_cast<float>(felsic.matteAlbedoGreen),
                                 static_cast<float>(felsic.matteAlbedoBlue)};

    properties.elevationMeters = columns->elevationMeters[columnIndex];
    properties.temperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    properties.surfaceThermalEmissivity = basaltMassFraction * basalt.surfaceThermalEmissivity +
                                          bulk.felsicMassFraction * felsic.surfaceThermalEmissivity +
                                          bulk.ironMassFraction * iron.surfaceThermalEmissivity;
    // Barometric surface atmospheric pressure P(h) = P_0 * exp(-h / H) from authoritative PlanetColumns::atmosphere.
    const double referenceSurfacePressurePascals =
        columns->parameters.enableAtmosphere ? std::max(0.0, columns->atmosphere.surfacePressurePascals) : 0.0;
    const double scaleHeightMeters = std::max(columns->atmosphere.scaleHeightMeters, 1000.0);
    const double localSurfacePressurePascals =
        referenceSurfacePressurePascals > 0.0
            ? (referenceSurfacePressurePascals *
               std::exp(std::clamp(-properties.elevationMeters / scaleHeightMeters, -20.0, 20.0)))
            : 0.0;
    properties.pressureGigapascals = localSurfacePressurePascals * 1.0e-9;
    properties.densityKilogramsPerCubicMeter = bulk.bulkDensityKilogramsPerCubicMeter;
    properties.ironFraction = ironFraction;
    properties.liquidFraction =
        bulk.totalMassKilograms > 0.0 ? readColumnEffectiveSurfaceLiquidFraction(*columns, columnIndex) : 0.0;
    properties.gravityMetersPerSecondSquared = columns->parameters.surfaceGravityMetersPerSecondSquared;
    properties.matteAlbedoRgb =
        computeCrustalMatteSurfaceAlbedoRgb(basaltAlbedo, felsicAlbedo, felsicFraction, ironFraction);
    return properties;
}

} // namespace derivean::engine::surfaceExplorer
