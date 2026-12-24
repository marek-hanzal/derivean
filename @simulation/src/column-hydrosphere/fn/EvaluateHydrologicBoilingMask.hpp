#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

struct HydrologicBoilingEvaluation {
    double drainedBufferMassKilograms = 0.0;
    double boiledWaterMassKilograms = 0.0;
    double localFlashBoiledMassKilograms = 0.0;
    double totalSubBoilingAreaSquareMeters = 0.0;
    bool boiledEntireInventoryToVapor = false;
    bool hasSubBoilingSurface = false;
};

[[nodiscard]] bool isColumnMoltenOrSupercritical(const planetColumns::PlanetColumns& columns,
                                                 std::size_t columnIndex) noexcept;

[[nodiscard]] double computeEffectiveLocalBoilingThresholdKelvin(const planetColumns::PlanetColumns& columns,
                                                                 double meanSurfaceTemperatureKelvin) noexcept;

[[nodiscard]] HydrologicBoilingEvaluation evaluateHydrologicBoilingMask(planetColumns::PlanetColumns& columns,
                                                                        std::vector<double>& routedColumnWaterMassOut,
                                                                        std::vector<std::uint8_t>& subBoilingMaskOut,
                                                                        core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
