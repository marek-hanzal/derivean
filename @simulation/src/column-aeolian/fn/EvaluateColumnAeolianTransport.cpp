#include "column-aeolian/fn/EvaluateColumnAeolianTransport.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-aeolian/fn/EvaluateColumnAeolianBedformPotentials.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAeolian {

ColumnAeolianTransportSnapshot evaluateColumnAeolianTransport(
    const planetColumns::PlanetColumns& columns, const columnHydrosphere::PlanetarySurfaceWindField& windField,
    const columnHydrosphere::ColumnHydrologicDrainageSnapshot& drainageSnapshot, double elapsedSeconds,
    core::WorkQueue* workQueue) {
    ColumnAeolianTransportSnapshot snapshot{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return snapshot;
    }

    const std::uint32_t cellCount = columns.columnCount();
    snapshot.localFrictionVelocityMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.moistureInhibitedThresholdVelocityMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.localSaltationMassFluxKilogramsPerMeterSecond.assign(cellCount, 0.0f);
    snapshot.aerodynamicDragLengthMeters.assign(cellCount, 0.0f);
    snapshot.sandAccumulationPotential.assign(cellCount, 0.0f);
    snapshot.deflationLagPotential.assign(cellCount, 0.0f);

    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0)) {
        return snapshot;
    }

    const auto& grid = *columns.grid;
    const double meanTemperatureKelvin = std::max(
        planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                                                     referenceEarthSurfaceTemperatureKelvin, workQueue),
        10.0);
    snapshot.globalRegime = evaluatePlanetaryAeolianRegime(columns, elapsedSeconds, meanTemperatureKelvin);

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfacePressure = columns.atmosphere.surfacePressurePascals;
    const double meanMolarMass = columns.atmosphere.meanMolarMassKilogramsPerMole;
    const double rootLandDragCoefficient = std::sqrt(surfaceAerodynamicDragCoefficient);
    const double referenceFluxScale = std::max(snapshot.globalRegime.saltationMassFluxKilogramsPerMeterSecond,
                                               minimumReferenceSaltationMassFluxKilogramsPerMeterSecond);
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto columnIndex = static_cast<std::uint32_t>(index);
                const double localTemperature = std::max(columns.surfaceTemperatureKelvin[columnIndex], 10.0);
                const double localAirDensity = computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(
                    surfacePressure, meanMolarMass, localTemperature);
                if (!(localAirDensity > 0.0)) {
                    continue;
                }

                const double optimalDiameter = computeShaoLuOptimalGrainDiameterMeters(
                    referenceSilicateGrainDensityKilogramsPerCubicMeter, localAirDensity, gravity);
                const double dragLengthMeters = computeAerodynamicDragLengthMeters(
                    referenceSilicateGrainDensityKilogramsPerCubicMeter, localAirDensity, optimalDiameter);
                const double dryFluidThreshold = computeShaoLuThresholdFrictionVelocityMetersPerSecond(
                    optimalDiameter, referenceSilicateGrainDensityKilogramsPerCubicMeter, localAirDensity, gravity);
                snapshot.aerodynamicDragLengthMeters[columnIndex] = static_cast<float>(dragLengthMeters);

                const double localWindSpeed =
                    columnIndex < windField.windSpeedTenMetersPerSecond.size()
                        ? std::max(0.0, static_cast<double>(windField.windSpeedTenMetersPerSecond[columnIndex]))
                        : 0.0;
                const double localFrictionVelocity = rootLandDragCoefficient * localWindSpeed;
                snapshot.localFrictionVelocityMetersPerSecond[columnIndex] = static_cast<float>(localFrictionVelocity);

                const bool hasPrecipitationField =
                    columnIndex < drainageSnapshot.grossPrecipitationMetersPerSecond.size();
                const double localPrecipitation =
                    hasPrecipitationField
                        ? std::max(0.0,
                                   static_cast<double>(drainageSnapshot.grossPrecipitationMetersPerSecond[columnIndex]))
                        : 0.0;
                const double localAridity =
                    columnIndex < drainageSnapshot.budykoAridityIndex.size()
                        ? std::max(0.0, static_cast<double>(drainageSnapshot.budykoAridityIndex[columnIndex]))
                        : 100.0;
                const double topsoilMoisturePercent =
                    computeTopsoilGravimetricMoisturePercent(localAridity, localPrecipitation);
                const double moistureMultiplier = computeFecanMoistureThresholdMultiplier(topsoilMoisturePercent);
                double vegetationStressRatio = 1.0;
                if (columns.parameters.enableBiosphere) {
                    const double biomassDensity =
                        columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns,
                                                                                                     columnIndex);
                    if (biomassDensity > 0.0) {
                        const double leafAreaIndex =
                            columnBiosphere::evaluateColumnVegetationTraits(biomassDensity).leafAreaIndex;
                        vegetationStressRatio = evaluateAeolianVegetationStressRatio(leafAreaIndex);
                    }
                }
                const double dryImpactThreshold =
                    computeKokImpactThresholdFrictionVelocityMetersPerSecond(dryFluidThreshold);
                const double bareWetFluidThreshold = dryFluidThreshold * moistureMultiplier;
                const double wetFluidThreshold = vegetationStressRatio < 1.0
                                                     ? (bareWetFluidThreshold / vegetationStressRatio)
                                                     : bareWetFluidThreshold;
                const double wetImpactThreshold =
                    computeKokImpactThresholdFrictionVelocityMetersPerSecond(wetFluidThreshold);
                snapshot.moistureInhibitedThresholdVelocityMetersPerSecond[columnIndex] =
                    static_cast<float>(wetFluidThreshold);

                const double subaerialExposure =
                    detail::computeLocalShorelineFreeboardExposure(grid, columns, columnIndex);
                const double solidCompetence = columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex);
                const double seaIceCover = columnIndex < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0)
                                               : 0.0;
                const double snowCover =
                    columnIndex < drainageSnapshot.equilibriumSnowIceFraction.size()
                        ? std::clamp(static_cast<double>(drainageSnapshot.equilibriumSnowIceFraction[columnIndex]), 0.0,
                                     1.0)
                        : 0.0;
                const double glacierCover =
                    columnIndex < drainageSnapshot.equilibriumGlacierFraction.size()
                        ? std::clamp(static_cast<double>(drainageSnapshot.equilibriumGlacierFraction[columnIndex]), 0.0,
                                     1.0)
                        : 0.0;
                const double cryosphereCover = std::max(seaIceCover, std::max(snowCover, glacierCover));
                const double exposedSurfaceFactor =
                    solidCompetence * subaerialExposure * std::clamp(1.0 - cryosphereCover, 0.0, 1.0);
                if (!(exposedSurfaceFactor > 0.0) || !(localFrictionVelocity > 0.0)) {
                    continue;
                }

                // Dry convective desert boundary layers generate mesoscale gust/thermal friction velocity driven by
                // surface sensible heating and aridity even where climatological mean subtropical trade winds slacken
                // (Rennó & Ingersoll 1996; Kok et al. 2012; Shao & Lu 2000; docs/credits.md). Strictly zero on wet,
                // frozen, vacuum, or non-arid columns.
                const double aridConvectiveWeight =
                    math::evaluateSmoothStep(dryConvectiveGustLowerAridityIndex, dryConvectiveGustUpperAridityIndex,
                                             localAridity) *
                    math::evaluateSmoothStep(dryConvectiveGustLowerTemperatureKelvin,
                                             dryConvectiveGustUpperTemperatureKelvin, localTemperature);
                const double dryConvectiveGustFrictionVelocity =
                    aridConvectiveWeight * exposedSurfaceFactor * dryConvectiveGustCharacteristicVelocityRatio *
                    snapshot.globalRegime.characteristicWindFrictionVelocityMetersPerSecond;
                const double effectiveFrictionVelocity =
                    std::hypot(localFrictionVelocity, dryConvectiveGustFrictionVelocity);

                const double soilSurfaceFrictionVelocity = vegetationStressRatio < 1.0
                                                               ? (effectiveFrictionVelocity * vegetationStressRatio)
                                                               : effectiveFrictionVelocity;
                const double rawSaltationFlux = computeMoistureInhibitedKokSaltationMassFluxKilogramsPerMeterSecond(
                    localAirDensity, gravity, soilSurfaceFrictionVelocity, dryImpactThreshold, moistureMultiplier);
                const double localSaltationFlux = rawSaltationFlux * exposedSurfaceFactor;
                snapshot.localSaltationMassFluxKilogramsPerMeterSecond[columnIndex] =
                    static_cast<float>(localSaltationFlux);
                if (!(localSaltationFlux > 0.0)) {
                    continue;
                }

                detail::evaluateColumnAeolianBedformPotentials(
                    grid, columns, drainageSnapshot, columnIndex, exposedSurfaceFactor, effectiveFrictionVelocity,
                    wetImpactThreshold, localSaltationFlux, referenceFluxScale, hasImpactFluence, hasPrecipitationField,
                    localPrecipitation, localAridity, snapshot.sandAccumulationPotential[columnIndex],
                    snapshot.deflationLagPotential[columnIndex]);
            }
        });

    return snapshot;
}

} // namespace derivean::simulation::columnAeolian
