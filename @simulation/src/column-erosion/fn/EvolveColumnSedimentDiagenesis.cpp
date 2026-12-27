#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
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

                const double surfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[index];
                const double lithosphereThicknessMeters = columns.lithosphereThicknessMeters[index];
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperatureKelvin, columns.surfaceLiquidFraction[index], lithosphereThicknessMeters);
                const double initialSedimentThicknessMeters =
                    planetColumns::computeColumnSedimentThicknessMeters(columns, index, cellArea);
                const auto lithosphereGeometry =
                    planetColumns::computeColumnLithosphereGeometry(columns, static_cast<std::uint32_t>(index));
                const double surfaceGeothermKelvinPerMeter = planetColumns::computeColumnSurfaceGeothermKelvinPerMeter(
                    surfaceTemperatureKelvin, columns.mantleTemperatureKelvin[index],
                    columns.felsicThicknessMeters[index], lithosphereGeometry.thermalLithosphereThicknessMeters);
                // Upper-crustal sedimentary burial temperature along the 1D conductive geotherm (Walderhaug 1996):
                // surficial soils, reefs, evaporites, and volcanic edifices experience surfaceTemperatureKelvin,
                // whereas buried clastics experience mid-pile burial temperature rather than deep 40 km Moho heat.
                const double upperCrustTemperatureCeilingKelvin =
                    std::max(surfaceTemperatureKelvin, columns.mantleTemperatureKelvin[index]);
                const double sedimentBurialTemperatureKelvin = std::min(
                    upperCrustTemperatureCeilingKelvin,
                    surfaceTemperatureKelvin + surfaceGeothermKelvinPerMeter * (0.5 * initialSedimentThicknessMeters));
                const double surfaceMetamorphicIntensity =
                    surfaceTemperatureKelvin > metamorphicRecrystallizationLowerTemperatureKelvin
                        ? math::evaluateSmoothStep(metamorphicRecrystallizationLowerTemperatureKelvin,
                                                   metamorphicRecrystallizationUpperTemperatureKelvin,
                                                   surfaceTemperatureKelvin)
                        : 0.0;
                const double burialMetamorphicIntensity =
                    sedimentBurialTemperatureKelvin > metamorphicRecrystallizationLowerTemperatureKelvin
                        ? math::evaluateSmoothStep(metamorphicRecrystallizationLowerTemperatureKelvin,
                                                   metamorphicRecrystallizationUpperTemperatureKelvin,
                                                   sedimentBurialTemperatureKelvin)
                        : 0.0;
                const double magmaticIntensity =
                    surfaceAccessibleLiquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold
                        ? math::evaluateSmoothStep(magmaticLithologyResetLiquidFractionLowerThreshold,
                                                   magmaticLithologyResetLiquidFractionUpperThreshold,
                                                   surfaceAccessibleLiquidFraction)
                        : 0.0;
                const double surfaceResetRatePerSecond =
                    (surfaceMetamorphicIntensity / metamorphicRecrystallizationTimescaleSeconds) +
                    (magmaticIntensity / magmaticLithologyResetTimescaleSeconds);
                const double burialResetRatePerSecond =
                    (burialMetamorphicIntensity / metamorphicRecrystallizationTimescaleSeconds) +
                    (magmaticIntensity / magmaticLithologyResetTimescaleSeconds);
                if (surfaceResetRatePerSecond > 0.0 || burialResetRatePerSecond > 0.0) {
                    auto attenuateAndSnap = [](double& field, double retention) noexcept {
                        const double updated = field * retention;
                        field = updated > 1.0e-12 ? updated : 0.0;
                    };
                    if (burialResetRatePerSecond > 0.0) {
                        const double burialRetention =
                            std::exp(-std::min(burialResetRatePerSecond * durationSeconds, 80.0));
                        attenuateAndSnap(columns.coarseSiliciclasticMassKilograms[index], burialRetention);
                        attenuateAndSnap(columns.fineSiliciclasticMassKilograms[index], burialRetention);
                    }
                    if (surfaceResetRatePerSecond > 0.0) {
                        const double surfaceRetention =
                            std::exp(-std::min(surfaceResetRatePerSecond * durationSeconds, 80.0));
                        attenuateAndSnap(columns.soilRegolithMassKilograms[index], surfaceRetention);
                        attenuateAndSnap(columns.biogenicCarbonateCarbonDioxideMassKilograms[index], surfaceRetention);
                        attenuateAndSnap(columns.evaporiteThicknessMeters[index], surfaceRetention);
                        attenuateAndSnap(columns.maficVolcanicEdificeThicknessMeters[index], surfaceRetention);
                        attenuateAndSnap(columns.felsicVolcanicEdificeThicknessMeters[index], surfaceRetention);
                        attenuateAndSnap(columns.glacialErosionDepthMeters[index], surfaceRetention);
                    }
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
                    std::clamp(std::max(0.0, sedimentBurialTemperatureKelvin - diagenesisReferenceTemperatureKelvin) /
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
