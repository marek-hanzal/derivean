#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnErosion {

void evolveColumnSedimentDiagenesis(planetColumns::PlanetColumns& columns, double durationSeconds,
                                    bool dissolveSubmergedEvaporites, core::WorkQueue* workQueue,
                                    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext) {
    if (!columns.grid || columns.columnCount() == 0U || !(durationSeconds > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double submergedEvaporiteRetention =
        dissolveSubmergedEvaporites ? std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0))
                                    : 1.0;
    const bool hasActiveAtmosphere =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasLocalClimateContext = hasActiveAtmosphere && climateContext != nullptr && climateContext->valid;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                if (dissolveSubmergedEvaporites && columns.waterMassKilograms[index] > 0.0 &&
                    columns.evaporiteThicknessMeters[index] > 0.0) {
                    const double dissolved = columns.evaporiteThicknessMeters[index] * submergedEvaporiteRetention;
                    columns.evaporiteThicknessMeters[index] = dissolved > 1.0e-9 ? dissolved : 0.0;
                }
                // Local, continuous subaerial hydrologic volcanic edifice topographic decay (Karátson et al. 1999):
                // vanishes smoothly underwater (>= 5 m depth), in freezing climates (<= 266 K), and in hyper-arid
                // regions (zero local precipitation) while preserving exact semigroup invariance.
                if (hasLocalClimateContext && index < climateContext->grossPrecipitationMetersPerSecond.size() &&
                    (columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0 ||
                     columns.maficVolcanicEdificeThicknessMeters[index] > 0.0)) {
                    const double cellWaterDepthMeters =
                        std::max(0.0, columns.waterMassKilograms[index]) /
                        (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
                    const double subaerialFactor =
                        1.0 - math::evaluateSmoothStep(0.0, volcanicEdificeSubaerialSubmergenceDepthMeters,
                                                       cellWaterDepthMeters);
                    const double liquidClimateFactor = math::evaluateSmoothStep(
                        volcanicEdificeLiquidClimateLowerTemperatureKelvin,
                        volcanicEdificeLiquidClimateUpperTemperatureKelvin, columns.surfaceTemperatureKelvin[index]);
                    const double rawPrecipitation = climateContext->grossPrecipitationMetersPerSecond[index];
                    const double localPrecipitation =
                        std::isfinite(rawPrecipitation) ? std::max(0.0, rawPrecipitation) : 0.0;
                    const double localHydrologicIntensity =
                        std::clamp(localPrecipitation / volcanicEdificeReferencePrecipitationMetersPerSecond, 0.0,
                                   volcanicEdificeMaximumHydrologicIntensityFactor) *
                        liquidClimateFactor * subaerialFactor;
                    if (localHydrologicIntensity > 0.0) {
                        const double effectiveDurationSeconds = localHydrologicIntensity * durationSeconds;
                        if (columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0) {
                            const double felsicEdificeRetention = std::exp(-std::min(
                                effectiveDurationSeconds / felsicVolcanicEdificeTopographicDecayTimescaleSeconds,
                                60.0));
                            const double decayedFelsic =
                                columns.felsicVolcanicEdificeThicknessMeters[index] * felsicEdificeRetention;
                            columns.felsicVolcanicEdificeThicknessMeters[index] =
                                decayedFelsic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedFelsic : 0.0;
                        }
                        if (columns.maficVolcanicEdificeThicknessMeters[index] > 0.0) {
                            const double maficEdificeRetention = std::exp(-std::min(
                                effectiveDurationSeconds / maficVolcanicEdificeTopographicDecayTimescaleSeconds, 60.0));
                            const double decayedMafic =
                                columns.maficVolcanicEdificeThicknessMeters[index] * maficEdificeRetention;
                            columns.maficVolcanicEdificeThicknessMeters[index] =
                                decayedMafic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedMafic : 0.0;
                        }
                    }
                }

                const double crustTemperature = columns.crustTemperatureKelvin[index];
                const double liquidFraction = columns.surfaceLiquidFraction[index];
                const double metamorphicIntensity =
                    crustTemperature > metamorphicRecrystallizationLowerTemperatureKelvin
                        ? math::evaluateSmoothStep(metamorphicRecrystallizationLowerTemperatureKelvin,
                                                   metamorphicRecrystallizationUpperTemperatureKelvin, crustTemperature)
                        : 0.0;
                const double magmaticIntensity =
                    liquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold
                        ? math::evaluateSmoothStep(magmaticLithologyResetLiquidFractionLowerThreshold,
                                                   magmaticLithologyResetLiquidFractionUpperThreshold, liquidFraction)
                        : 0.0;
                const double resetRatePerSecond =
                    (metamorphicIntensity / metamorphicRecrystallizationTimescaleSeconds) +
                    (magmaticIntensity / magmaticLithologyResetTimescaleSeconds);
                if (resetRatePerSecond > 0.0) {
                    const double retention = std::exp(-std::min(resetRatePerSecond * durationSeconds, 80.0));
                    auto attenuateAndSnap = [retention](double& field) noexcept {
                        const double updated = field * retention;
                        field = updated > 1.0e-12 ? updated : 0.0;
                    };
                    attenuateAndSnap(columns.coarseSiliciclasticMassKilograms[index]);
                    attenuateAndSnap(columns.fineSiliciclasticMassKilograms[index]);
                    attenuateAndSnap(columns.soilRegolithMassKilograms[index]);
                    attenuateAndSnap(columns.biogenicCarbonateCarbonDioxideMassKilograms[index]);
                    attenuateAndSnap(columns.evaporiteThicknessMeters[index]);
                    attenuateAndSnap(columns.maficVolcanicEdificeThicknessMeters[index]);
                    attenuateAndSnap(columns.felsicVolcanicEdificeThicknessMeters[index]);
                    attenuateAndSnap(columns.glacialErosionDepthMeters[index]);
                    planetColumns::clampColumnRockCycleBounds(columns, index);
                }

                const double sedimentThicknessMeters =
                    planetColumns::computeColumnSedimentThicknessMeters(columns, index, cellArea);
                if (!(sedimentThicknessMeters > 0.0)) {
                    columns.sedimentLithificationFraction[index] = 0.0;
                    continue;
                }
                const double burialAcceleration = 1.0 + sedimentThicknessMeters / diagenesisBurialDepthScaleMeters;
                const double thermalExponent =
                    std::clamp(std::max(0.0, crustTemperature - diagenesisReferenceTemperatureKelvin) /
                                   diagenesisThermalAccelerationScaleKelvin,
                               0.0, 6.0);
                const double thermalAcceleration = std::exp(thermalExponent);
                const double diagenesisTimescaleSeconds =
                    referenceSedimentDiagenesisTimescaleSeconds / (burialAcceleration * thermalAcceleration);
                const double unlithifiedRetention =
                    std::exp(-std::min(durationSeconds / std::max(diagenesisTimescaleSeconds, 1.0), 80.0));
                const double previousLithification = std::clamp(columns.sedimentLithificationFraction[index], 0.0, 1.0);
                columns.sedimentLithificationFraction[index] =
                    std::clamp(1.0 - (1.0 - previousLithification) * unlithifiedRetention, 0.0, 1.0);
            }
        });
}

} // namespace derivean::simulation::columnErosion
