#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"

#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"

#include <cstdint>

namespace derivean::simulation::columnHydrosphere::detail {

void finalizeHydrosphereTerrestrialCryosphereContext(const planetColumns::PlanetColumns& columns,
                                                     HydrosphereErosionClimateContext& erosionClimateContextInOut) {
    if (!erosionClimateContextInOut.valid || !columns.grid) {
        return;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (erosionClimateContextInOut.subBoilingMask.size() != cellCount ||
        erosionClimateContextInOut.grossPrecipitationMetersPerSecond.size() != cellCount ||
        erosionClimateContextInOut.potentialEvaporationMetersPerSecond.size() != cellCount) {
        return;
    }
    erosionClimateContextInOut.equilibriumSnowIceFraction.assign(cellCount, 0.0F);
    erosionClimateContextInOut.equilibriumGlacierFraction.assign(cellCount, 0.0F);
    erosionClimateContextInOut.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (erosionClimateContextInOut.subBoilingMask[cellIndex] == 0U) {
            continue;
        }
        const bool subaerialSolidLand =
            !(columns.waterMassKilograms[cellIndex] > 0.0) &&
            !planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[cellIndex],
                                                                columns.surfaceLiquidFraction[cellIndex],
                                                                columns.lithosphereThicknessMeters[cellIndex]);
        if (!subaerialSolidLand) {
            continue;
        }
        const auto cryosphere = columnClimate::evaluateTerrestrialCryosphereEquilibrium(
            columns.surfaceTemperatureKelvin[cellIndex],
            erosionClimateContextInOut.grossPrecipitationMetersPerSecond[cellIndex],
            erosionClimateContextInOut.potentialEvaporationMetersPerSecond[cellIndex]);
        erosionClimateContextInOut.equilibriumSnowIceFraction[cellIndex] = cryosphere.equilibriumSnowIceFraction;
        erosionClimateContextInOut.equilibriumGlacierFraction[cellIndex] = cryosphere.equilibriumGlacierFraction;
        erosionClimateContextInOut.snowfallMassBalanceMetersPerSecond[cellIndex] =
            cryosphere.netSnowfallMassBalanceMetersPerSecond;
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
