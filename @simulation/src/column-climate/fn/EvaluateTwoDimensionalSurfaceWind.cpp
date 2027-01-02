#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-climate/fn/OrographicWindDeflectionHelpers.hpp"
#include "column-climate/fn/SmoothRegionalThermalAnomaly.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/SurfaceWindLatitudeCache.hpp"
#include "column-climate/fn/TwoDimensionalSurfaceWindHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnClimate {

void evaluateThreeCellBaseWindFactors(double sineLatitude, double& eastFactorOut, double& northFactorOut) noexcept {
    const double clampedSine = std::clamp(sineLatitude, -1.0, 1.0);
    const double absoluteLatitudeDegrees = std::asin(std::abs(clampedSine)) * (180.0 / std::numbers::pi);
    const double hemisphereSign = clampedSine >= 0.0 ? 1.0 : -1.0;

    const double tradeToWesterlyBlend = math::evaluateSmoothStep(24.0, 36.0, absoluteLatitudeDegrees);
    const double westerlyToPolarBlend = math::evaluateSmoothStep(58.0, 70.0, absoluteLatitudeDegrees);
    const double zonalDirectionSign = (-1.0 + 2.0 * tradeToWesterlyBlend) * (1.0 - 2.0 * westerlyToPolarBlend);

    const double tradeOffset = (absoluteLatitudeDegrees - 15.0) / 9.0;
    const double stormTrackOffset = (absoluteLatitudeDegrees - 49.0) / 10.5;
    const double subtropicalOffset = (absoluteLatitudeDegrees - 28.0) / 5.5;
    const double tradePeak = 0.45 * std::exp(-0.5 * tradeOffset * tradeOffset);
    const double stormTrackPeak = 0.85 * std::exp(-0.5 * stormTrackOffset * stormTrackOffset);
    const double subtropicalCalm = 1.0 - 0.55 * std::exp(-0.5 * subtropicalOffset * subtropicalOffset);
    const double polarTaper = 1.0 - 0.65 * math::evaluateSmoothStep(72.0, 89.0, absoluteLatitudeDegrees);
    const double beltSpeedFactor = (0.55 + tradePeak + stormTrackPeak) * subtropicalCalm * polarTaper;

    const double meridionalFactor =
        (-0.35 * (1.0 - tradeToWesterlyBlend) + 0.18 * tradeToWesterlyBlend * (1.0 - westerlyToPolarBlend) -
         0.22 * westerlyToPolarBlend) *
        hemisphereSign;
    eastFactorOut = zonalDirectionSign * beltSpeedFactor;
    northFactorOut = meridionalFactor * beltSpeedFactor;
}

void evaluateTwoDimensionalSurfaceWindInto(const planetColumns::PlanetColumns& columns,
                                           TwoDimensionalSurfaceWindField& field, double elapsedSeconds,
                                           core::WorkQueue* workQueue, bool computeAtmosphericStreamfunction,
                                           double planetaryRotationRateRadiansPerSecond) {
    clearTwoDimensionalSurfaceWindField(field);
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    field.windEastMetersPerSecond.assign(cellCount, 0.0);
    field.windNorthMetersPerSecond.assign(cellCount, 0.0);
    field.windSpeedTenMetersPerSecond.assign(cellCount, 0.0);
    if (computeAtmosphericStreamfunction) {
        field.atmosphericStreamfunctionSquareMetersPerSecond.assign(cellCount, 0.0);
        field.atmosphericEdgeFluxCubicMetersPerSecond.assign(grid.edges.size(), 0.0);
    }

    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0)) {
        return;
    }

    const double meanSurfaceTemperatureKelvin =
        std::max(planetColumns::computeSolidAngleWeightedMean(
                     grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                     columnAeolian::referenceEarthSurfaceTemperatureKelvin, activeWorkQueue),
                 10.0);
    field.meanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;

    const auto aeolianRegime =
        columnAeolian::evaluatePlanetaryAeolianRegime(columns, elapsedSeconds, meanSurfaceTemperatureKelvin);
    const double landFrictionVelocity = aeolianRegime.characteristicWindFrictionVelocityMetersPerSecond;
    if (!(aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter > 0.0) || !(landFrictionVelocity > 0.0)) {
        return;
    }

    const double referenceLandWindSpeed =
        std::min(landFrictionVelocity / std::sqrt(columnAeolian::surfaceAerodynamicDragCoefficient),
                 columnHydrosphere::maximumOceanWindSpeedMetersPerSecond);
    const double referenceOceanWindSpeed =
        columnHydrosphere::solveLargePondOpenOceanWindSpeedMetersPerSecond(landFrictionVelocity);
    field.referenceLandWindSpeedMetersPerSecond = referenceLandWindSpeed;
    field.referenceOceanWindSpeedMetersPerSecond = referenceOceanWindSpeed;
    field.surfaceAirDensityKilogramsPerCubicMeter = aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter;

    auto geometryScan = detail::scanSurfaceWindColumnGeometry(columns, meanSurfaceTemperatureKelvin, activeWorkQueue);
    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    const auto latitudeCache = detail::acquireStaticSurfaceWindLatitudeCache(grid);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double streamfunctionReferenceSpeed = 0.5 * (referenceLandWindSpeed + referenceOceanWindSpeed);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    if (columns.parameters.uniformInsolationControl) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, activeWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double speed =
                        geometryScan.openWaterMask[index] != 0U ? referenceOceanWindSpeed : referenceLandWindSpeed;
                    field.windEastMetersPerSecond[index] = speed;
                    field.windNorthMetersPerSecond[index] = 0.0;
                    field.windSpeedTenMetersPerSecond[index] = speed;
                    if (computeAtmosphericStreamfunction) {
                        field.atmosphericStreamfunctionSquareMetersPerSecond[index] =
                            -planetRadiusMeters * streamfunctionReferenceSpeed * latitudeCache->latitudeRadians[index];
                    }
                }
            });
        if (computeAtmosphericStreamfunction) {
            detail::populateAtmosphericEdgeFluxesFromStreamfunction(
                grid, *dualTopology, field.atmosphericStreamfunctionSquareMetersPerSecond,
                field.atmosphericEdgeFluxCubicMetersPerSecond, activeWorkQueue);
        }
        field.seaLevelReducedTemperatureKelvin.assign(geometryScan.seaLevelReducedTemperatureKelvin.begin(),
                                                      geometryScan.seaLevelReducedTemperatureKelvin.end());
        return;
    }

    std::array<double, zonalTemperatureLatitudeNodeCount> zonalTemperatureProfile{};
    scratchMemory::ScopedPooledVector<double> smoothedThermalAnomalyScratch(cellCount);
    auto& smoothedThermalAnomaly = smoothedThermalAnomalyScratch.get();
    const bool hasThermalAnomaly = detail::computeSmoothedRegionalThermalAnomaly(
        grid, geometryScan.diabaticWindForcingTemperatureKelvin, geometryScan.meanDiabaticWindForcingTemperatureKelvin,
        geometryScan.minimumDiabaticTemperatureKelvin, geometryScan.maximumDiabaticTemperatureKelvin,
        zonalTemperatureProfile, smoothedThermalAnomaly, activeWorkQueue);
    const bool hasTemperatureContrast = (geometryScan.maximumTemperatureKelvin -
                                         geometryScan.minimumTemperatureKelvin) > thermalAnomalyMinimumSpanKelvin;

    const double specificGasConstantAir =
        material::universalGasConstantJoulesPerMoleKelvin / columns.atmosphere.meanMolarMassKilogramsPerMole;
    const double pressureCoupling =
        columns.atmosphere.surfacePressurePascals /
        (columns.atmosphere.surfacePressurePascals + columnAeolian::thinAtmosphereRadiativeDampingPressurePascals);
    const double thermalPressureCoupling =
        matsunoGillThermalPressureDepthFactor * specificGasConstantAir * pressureCoupling;
    const double rayleighFriction = planetaryBoundaryLayerRayleighFrictionPerSecond;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double sineLatitude = latitudeCache->sineLatitude[index];
                const double localReferenceSpeed =
                    geometryScan.openWaterMask[index] != 0U ? referenceOceanWindSpeed : referenceLandWindSpeed;
                double baseEastFactor = latitudeCache->baseEastFactor[index];
                const double baseNorthFactor = latitudeCache->baseNorthFactor[index];
                if (hasTemperatureContrast) {
                    baseEastFactor += detail::computeZonalBaroclinicEastWindBoostFactor(
                        zonalTemperatureProfile, sineLatitude, planetRadiusMeters);
                }

                double windEast = baseEastFactor * localReferenceSpeed;
                double windNorth = baseNorthFactor * localReferenceSpeed;
                double streamfunctionPerturbation = 0.0;

                if (hasThermalAnomaly) {
                    double gradientEast = 0.0;
                    double gradientNorth = 0.0;
                    computeCellSurfaceTangentGradient(*dualTopology, smoothedThermalAnomaly, index, gradientEast,
                                                      gradientNorth);
                    const double coriolis = 2.0 * planetaryRotationRateRadiansPerSecond * sineLatitude;
                    const double denominator = coriolis * coriolis + rayleighFriction * rayleighFriction;
                    const double rawPerturbationEast = thermalPressureCoupling *
                                                       (rayleighFriction * gradientEast + coriolis * gradientNorth) /
                                                       denominator;
                    const double rawPerturbationNorth = thermalPressureCoupling *
                                                        (rayleighFriction * gradientNorth - coriolis * gradientEast) /
                                                        denominator;
                    const double rawMagnitude = std::hypot(rawPerturbationEast, rawPerturbationNorth);
                    const double speedCap = matsunoGillPerturbationReferenceSpeedRatio * localReferenceSpeed;
                    if (rawMagnitude > 1.0e-12 && speedCap > 0.0) {
                        const double scale = (speedCap * std::tanh(rawMagnitude / speedCap)) / rawMagnitude;
                        windEast += rawPerturbationEast * scale;
                        windNorth += rawPerturbationNorth * scale;
                    }
                    streamfunctionPerturbation =
                        -(coriolis * thermalPressureCoupling / denominator) * smoothedThermalAnomaly[index];
                }

                double slopeEast = 0.0;
                double slopeNorth = 0.0;
                computeCellSurfaceTangentGradient(*dualTopology, geometryScan.surfaceBoundaryHeightMeters, index,
                                                  slopeEast, slopeNorth);
                const double elevationAboveSeaLevelMeters = std::max(
                    0.0, geometryScan.surfaceBoundaryHeightMeters[index] - geometryScan.seaLevelReferenceMeters);
                detail::applyDimensionlessMountainWindBlocking(elevationAboveSeaLevelMeters,
                                                               latitudeCache->cellSpacingMeters[index], slopeEast,
                                                               slopeNorth, windEast, windNorth);

                double windSpeed = std::hypot(windEast, windNorth);
                if (windSpeed > columnHydrosphere::maximumOceanWindSpeedMetersPerSecond) {
                    const double clampScale = columnHydrosphere::maximumOceanWindSpeedMetersPerSecond / windSpeed;
                    windEast *= clampScale;
                    windNorth *= clampScale;
                    windSpeed = columnHydrosphere::maximumOceanWindSpeedMetersPerSecond;
                }
                field.windEastMetersPerSecond[index] = windEast;
                field.windNorthMetersPerSecond[index] = windNorth;
                field.windSpeedTenMetersPerSecond[index] = windSpeed;

                if (computeAtmosphericStreamfunction) {
                    const double zonalStreamfunction = planetRadiusMeters * streamfunctionReferenceSpeed *
                                                       latitudeCache->normalizedZonalStreamfunctionSample[index];
                    field.atmosphericStreamfunctionSquareMetersPerSecond[index] =
                        zonalStreamfunction + streamfunctionPerturbation;
                }
            }
        });

    if (computeAtmosphericStreamfunction) {
        detail::applyTopographicStreamfunctionDeflection(
            grid, geometryScan.surfaceBoundaryHeightMeters, geometryScan.seaLevelReferenceMeters,
            field.atmosphericStreamfunctionSquareMetersPerSecond, activeWorkQueue);
        detail::populateAtmosphericEdgeFluxesFromStreamfunction(
            grid, *dualTopology, field.atmosphericStreamfunctionSquareMetersPerSecond,
            field.atmosphericEdgeFluxCubicMetersPerSecond, activeWorkQueue);
    }
    field.seaLevelReducedTemperatureKelvin.assign(geometryScan.seaLevelReducedTemperatureKelvin.begin(),
                                                  geometryScan.seaLevelReducedTemperatureKelvin.end());
}

TwoDimensionalSurfaceWindField evaluateTwoDimensionalSurfaceWind(const planetColumns::PlanetColumns& columns,
                                                                 double elapsedSeconds, core::WorkQueue* workQueue,
                                                                 bool computeAtmosphericStreamfunction,
                                                                 double planetaryRotationRateRadiansPerSecond) {
    TwoDimensionalSurfaceWindField field{};
    evaluateTwoDimensionalSurfaceWindInto(columns, field, elapsedSeconds, workQueue, computeAtmosphericStreamfunction,
                                          planetaryRotationRateRadiansPerSecond);
    return field;
}

} // namespace derivean::simulation::columnClimate
