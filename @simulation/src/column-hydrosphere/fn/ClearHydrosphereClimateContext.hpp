#pragma once

#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"

namespace derivean::simulation::columnHydrosphere {

inline void resetHydrosphereErosionClimateContext(HydrosphereErosionClimateContext& context) noexcept {
    context.subBoilingMask.clear();
    context.grossPrecipitationMetersPerSecond.clear();
    context.potentialEvaporationMetersPerSecond.clear();
    context.equilibriumSnowIceFraction.clear();
    context.equilibriumGlacierFraction.clear();
    context.snowfallMassBalanceMetersPerSecond.clear();
    columnClimate::clearTwoDimensionalSurfaceWindField(context.surfaceWindField);
    context.activeSurfaceWindField = nullptr;
    context.valid = false;
}

} // namespace derivean::simulation::columnHydrosphere
