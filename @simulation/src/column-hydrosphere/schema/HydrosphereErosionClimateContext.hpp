#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Steady-state climate forcing exported by evolveColumnHydrosphere without redundant Helmholtz solves
// for coupled deep-time fluvial and coastal surface erosion.
struct HydrosphereErosionClimateContext {
    std::vector<std::uint8_t> subBoilingMask;
    std::vector<double> grossPrecipitationMetersPerSecond;
    std::vector<double> potentialEvaporationMetersPerSecond;
    std::vector<float> equilibriumSnowIceFraction;
    std::vector<float> equilibriumGlacierFraction;
    std::vector<double> snowfallMassBalanceMetersPerSecond;
    columnClimate::TwoDimensionalSurfaceWindField surfaceWindField{};
    // Non-owning pointer bound directly to StepClimateTransferCache::surfaceWindField when available so hydrosphere
    // skips ~2.3 MB/substep deep copies; falls back to owned surfaceWindField when null.
    const columnClimate::TwoDimensionalSurfaceWindField* activeSurfaceWindField = nullptr;
    bool valid = false;

    [[nodiscard]] const columnClimate::TwoDimensionalSurfaceWindField& resolvedSurfaceWindField() const noexcept {
        return activeSurfaceWindField != nullptr ? *activeSurfaceWindField : surfaceWindField;
    }
};

} // namespace derivean::simulation::columnHydrosphere
