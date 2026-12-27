// Cohesive surface erosion and coastal abrasion test suite (1,024 lines): verifies fluvial stream-power transport,
// wave-driven coastal cliff abrasion, structural damage weakening, mass/energy closure, and 1T == 4T bitwise parity.
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct CoastlineMetrics {
    double coastlinePerimeterMeters = 0.0;
    double dryLandAreaSquareMeters = 0.0;
    double dryLandAreaFraction = 0.0;
    double sphericalIsoperimetricRuggedness = 0.0;
    double maximumElevationMeters = -1.0e9;
    double minimumElevationMeters = 1.0e9;
    std::uint32_t coastlineEdgeCount = 0U;
};

[[nodiscard]] CoastlineMetrics computeCoastlineAndHypsometryMetrics(
    const planetColumns::PlanetColumns& columns) noexcept {
    CoastlineMetrics metrics{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    world::CompensatedSum dryAreaSum{};
    world::CompensatedSum totalAreaSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        world::accumulate(totalAreaSum, area);
        if (!(columns.waterMassKilograms[cellIndex] > 0.0)) {
            world::accumulate(dryAreaSum, area);
        }
        metrics.maximumElevationMeters = std::max(metrics.maximumElevationMeters, columns.elevationMeters[cellIndex]);
        metrics.minimumElevationMeters = std::min(metrics.minimumElevationMeters, columns.elevationMeters[cellIndex]);
    }
    world::CompensatedSum perimeterSum{};
    for (const auto& edge : grid.edges) {
        const bool firstIsWet = columns.waterMassKilograms[edge.firstCellIndex] > 0.0;
        const bool secondIsWet = columns.waterMassKilograms[edge.secondCellIndex] > 0.0;
        if (firstIsWet != secondIsWet) {
            world::accumulate(perimeterSum, edge.edgeLengthMeters);
            ++metrics.coastlineEdgeCount;
        }
    }
    metrics.coastlinePerimeterMeters = world::combined(perimeterSum);
    metrics.dryLandAreaSquareMeters = world::combined(dryAreaSum);
    const double totalArea = std::max(world::combined(totalAreaSum), 1.0);
    metrics.dryLandAreaFraction = metrics.dryLandAreaSquareMeters / totalArea;
    if (metrics.dryLandAreaSquareMeters > 0.0 && metrics.dryLandAreaSquareMeters < totalArea) {
        // Exact spherical isoperimetric ratio P^2 / (4 * pi * A * (1 - A / A_sphere)), equal to 1.0 for a circular cap.
        const double sphericalDenominator =
            4.0 * std::numbers::pi * metrics.dryLandAreaSquareMeters * (1.0 - metrics.dryLandAreaFraction);
        if (sphericalDenominator > 0.0) {
            metrics.sphericalIsoperimetricRuggedness =
                (metrics.coastlinePerimeterMeters * metrics.coastlinePerimeterMeters) / sphericalDenominator;
        }
    }
    return metrics;
}

void setColumnCrustMassAndTemperature(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                      double basaltThicknessMeters, double felsicThicknessMeters,
                                      double surfaceIronMassKilograms, double crustTemperatureKelvin,
                                      double surfaceTemperatureKelvin) noexcept {
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    columns.basaltMassKilograms[cellIndex] =
        basaltThicknessMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    columns.felsicMassKilograms[cellIndex] =
        felsicThicknessMeters * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    columns.surfaceIronMassKilograms[cellIndex] = surfaceIronMassKilograms;
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.lithosphereThicknessMeters[cellIndex] = 80'000.0;
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const double specificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        crustTemperatureKelvin, bulk.felsicMassFraction, bulk.ironMassFraction);
    columns.crustInternalEnergyJoules[cellIndex] = bulk.totalMassKilograms * specificEnthalpy;
    const auto thermalState =
        planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, bulk.felsicMassFraction, bulk.ironMassFraction);
    columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
    columns.impactCraters.cellSurfaceGenerationId[cellIndex] = 0U;
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildSyntheticContinentAndOceanPlanet(
    std::uint32_t subdivisionLevel, bool enableAtmosphere, double uniformSurfaceTemperatureKelvin,
    bool addDamagedSutureAndKeel) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1200.0;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }
    auto& columns = *initialized;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        // Circular continent centered near (+X, 0, 0) at the equator with a central mountain peak and flanking slopes.
        const double cosineDistanceFromContinentCenter = direction.coordinateX;
        const bool isContinent = cosineDistanceFromContinentCenter > 0.55;
        double felsicThicknessMeters = 0.0;
        double waterDepthMeters = 0.0;
        double brittleDamage = 0.05;
        double cratonicKeelMeters = 0.0;
        if (isContinent) {
            const double normalizedRadius = std::clamp((cosineDistanceFromContinentCenter - 0.55) / 0.45, 0.0, 1.0);
            felsicThicknessMeters = 24'000.0 + 18'000.0 * normalizedRadius;
            if (addDamagedSutureAndKeel) {
                // Northern margin (Y > 0.15): damaged weak tectonic suture; southern margin (Y < -0.15): intact keel.
                if (direction.coordinateY > 0.12) {
                    brittleDamage = 0.85;
                    cratonicKeelMeters = 0.0;
                    columns.lithosphereFabric[cellIndex] = 0.6;
                } else if (direction.coordinateY < -0.12) {
                    brittleDamage = 0.0;
                    cratonicKeelMeters = 100'000.0;
                    columns.lithosphereFabric[cellIndex] = -0.5;
                }
            }
        } else {
            felsicThicknessMeters = 0.0;
            waterDepthMeters = 2'500.0;
        }
        const double surfaceIronMass = (cellIndex % 17U == 0U) ? (1.0e14) : 0.0;
        setColumnCrustMassAndTemperature(columns, cellIndex, 7'000.0, felsicThicknessMeters, surfaceIronMass, 450.0,
                                         uniformSurfaceTemperatureKelvin);
        columns.brittleDamage[cellIndex] = brittleDamage;
        columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelMeters;
        if (cratonicKeelMeters > 0.0) {
            columns.lithosphereThicknessMeters[cellIndex] = 160'000.0;
        }
        columns.waterMassKilograms[cellIndex] =
            waterDepthMeters * std::max(grid.cellAreasSquareMeters[cellIndex], 1.0) * waterDensity;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
    }

    if (enableAtmosphere) {
        const double radius = columns.parameters.referenceRadiusMeters;
        const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
        const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
        columns.atmosphere.atmosphericCarbonDioxideMassKilograms = (5'000.0 * surfaceArea) / gravity;
        columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        columns.atmosphere.atmosphericNitrogenMassKilograms = (96'325.0 * surfaceArea) / gravity;
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere,
                                                                         uniformSurfaceTemperatureKelvin, 1200.0);
        columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea,
                                                        uniformSurfaceTemperatureKelvin);
    }
    planetColumns::computeColumnIsostasy(columns);
    return initialized;
}

[[nodiscard]] columnHydrosphere::HydrosphereErosionClimateContext buildUniformClimateContext(
    std::uint32_t cellCount, double grossPrecipitationMetersPerSecond, double potentialEvaporationMetersPerSecond) {
    columnHydrosphere::HydrosphereErosionClimateContext context{};
    context.subBoilingMask.assign(cellCount, 1U);
    context.grossPrecipitationMetersPerSecond.assign(cellCount, grossPrecipitationMetersPerSecond);
    context.potentialEvaporationMetersPerSecond.assign(cellCount, potentialEvaporationMetersPerSecond);
    context.valid = true;
    return context;
}

void checkClosedFormErosionLaws(int& failures) {
    // 1. Whipple-Tucker (1999) Q^0.5 * S scaling and Yuan et al. (2019) implicit slope-preserving depth limiter.
    const double baseDetachment = columnErosion::computeFluvialStreamPowerDetachmentRateMetersPerSecond(
        columnErosion::fluvialReferenceErodibilityMetersPerSecond, 4'000.0, 0.005);
    const double quadrupleDischargeDetachment = columnErosion::computeFluvialStreamPowerDetachmentRateMetersPerSecond(
        columnErosion::fluvialReferenceErodibilityMetersPerSecond, 16'000.0, 0.005);
    const double doubleSlopeDetachment = columnErosion::computeFluvialStreamPowerDetachmentRateMetersPerSecond(
        columnErosion::fluvialReferenceErodibilityMetersPerSecond, 4'000.0, 0.010);
    const double subThresholdShieldDetachment = columnErosion::computeFluvialStreamPowerDetachmentRateMetersPerSecond(
        columnErosion::fluvialReferenceErodibilityMetersPerSecond, 2'000.0, 0.0005,
        columnErosion::fluvialCriticalStreamPowerThreshold);
    requireSimulationNear(failures, "Whipple-Tucker stream power scales as Q^0.5", quadrupleDischargeDetachment,
                          2.0 * baseDetachment, 1.0e-15 * baseDetachment, "m/s");
    requireSimulationNear(failures, "Whipple-Tucker stream power scales linearly with slope S", doubleSlopeDetachment,
                          2.0 * baseDetachment, 1.0e-15 * baseDetachment, "m/s");
    requireSimulationCondition(
        failures, subThresholdShieldDetachment == 0.0,
        "Low-slope cratonic shield below critical stream-power threshold has exact 0.0 detachment");

    const double extremeStepSeconds = 1.0e10 * chronology::secondsPerJulianYear;
    const double incisedDrop = columnErosion::computeImplicitFluvialElevationIncisionMeters(
        0.18, columnErosion::fluvialReferenceErodibilityMetersPerSecond, 5.0e5, 800.0, 200'000.0, extremeStepSeconds);
    requireSimulationCondition(failures, incisedDrop > 0.0 && incisedDrop < 800.0,
                               "Yuan implicit fluvial limiter strictly prevents slope inversion for extreme timesteps");

    // 2. Davy-Lague (2009) / Yuan et al. (2019) detachment-limited gorge vs transport-limited foreland deposition.
    constexpr double cellArea = 5.0e10;
    const double gorgeDeposition = columnErosion::computeFluvialLocalDepositionFraction(cellArea, 10'000.0, 0.020);
    const double forelandDeposition = columnErosion::computeFluvialLocalDepositionFraction(cellArea, 1'000.0, 0.0003);
    const double aridLosingDeposition = columnErosion::computeFluvialLocalDepositionFraction(cellArea, 1.0, 0.001);
    requireSimulationCondition(
        failures, gorgeDeposition < 0.05 && forelandDeposition > 0.35 && aridLosingDeposition > 0.95,
        "Davy-Lague-Yuan deposition transitions cleanly from steep gorge to foreland and arid fan");

    // 3. Sunamura / Anderson / Ashton coastal wave power, incidence, shelf shoaling, and structural selectivity.
    const double openOceanWavePower = columnErosion::computeDeepWaterWavePowerFluxWattsPerMeter(2.5, 9.0, 9.80665);
    requireSimulationNear(failures, "Deep-water wave power flux matches rho*g^2/(64*pi)*H_s^2*T_p", openOceanWavePower,
                          27'574.0, 100.0, "W/m");
    const double windwardIncidence = columnErosion::computeCoastalWindwardIncidenceFactor(1.0);
    const double leewardIncidence = columnErosion::computeCoastalWindwardIncidenceFactor(-0.8);
    requireSimulationCondition(failures, windwardIncidence == 1.0 && leewardIncidence == 0.15,
                               "Coastal wave incidence gives 6.67x windward-to-leeward contrast");
    const double shallowShelf = columnErosion::computeCoastalShelfWaveTransmissionFactor(4.0);
    const double middleShelf = columnErosion::computeCoastalShelfWaveTransmissionFactor(150.0);
    const double deepShelf = columnErosion::computeCoastalShelfWaveTransmissionFactor(500.0);
    requireSimulationCondition(failures,
                               shallowShelf == 0.0 && middleShelf > 0.2 && middleShelf < 0.8 && deepShelf == 1.0,
                               "Anderson bathymetric shelf shoaling self-damps wave attack on shallow shelves");
    const double damagedSutureWeakness = columnErosion::computeCoastalStructuralWeaknessFactor(0.85, 0.90, 0.6, 0.0);
    const double intactKeelWeakness = columnErosion::computeCoastalStructuralWeaknessFactor(0.0, 0.0, -0.5, 100'000.0);
    requireSimulationCondition(failures, damagedSutureWeakness > 50.0 * intactKeelWeakness,
                               "Damaged tectonic suture erodes > 50x faster than intact cold cratonic keel");
}

void checkResolutionInvarianceAndDeltaDeposition(int& failures) {
    // 1. L4 vs L5 Whipple-Tucker Q^0.5 * S headwater step invariance on identical elevation relief.
    auto measurePeakElevationIncision = [&](std::uint32_t subdivisionLevel) -> double {
        auto built = buildSyntheticContinentAndOceanPlanet(subdivisionLevel, true, 290.0, false);
        if (!built) {
            return -1.0;
        }
        auto columns = std::move(*built);
        const std::uint32_t cellCount = columns.columnCount();
        // Build a single isolated conical plateau step centered on cell 0 with identical ~2.0 km peak drop across L4
        // and L5 at bulk continental density 2,830 kg/m^3.
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setColumnCrustMassAndTemperature(columns, cellIndex, 7'000.0, cellIndex == 0U ? 34'000.0 : 20'000.0, 0.0,
                                             450.0, 290.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.brittleDamage[cellIndex] = 0.0;
        }
        planetColumns::computeColumnIsostasy(columns);
        const double peakBefore = columns.elevationMeters[0U];
        const auto climate = buildUniformClimateContext(cellCount, 1.5 / chronology::secondsPerJulianYear,
                                                        0.5 / chronology::secondsPerJulianYear);
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
        };
        auto summary = columnErosion::evolveColumnSurfaceErosion(columns, interval, climate, {});
        if (!summary) {
            return -1.0;
        }
        return peakBefore - columns.elevationMeters[0U];
    };
    const double incisionLevelFour = measurePeakElevationIncision(4U);
    const double incisionLevelFive = measurePeakElevationIncision(5U);
    const double resolutionRatio = (incisionLevelFour > 0.0) ? (incisionLevelFive / incisionLevelFour) : 0.0;
    requireSimulationCondition(
        failures, incisionLevelFour > 5.0 && resolutionRatio > 0.80 && resolutionRatio < 1.25,
        "Whipple-Tucker m=0.5 n=1.0 headwater elevation incision stays invariant between L4 and L5");

    // 2. Prograding coastal river-mouth delta & deeper shelf fan deposition + 500 m bedrock floor.
    auto deltaBuilt = buildSyntheticContinentAndOceanPlanet(3U, false, 290.0, false);
    requireSimulationCondition(failures, deltaBuilt.has_value(), "Synthetic delta planet initializes");
    if (!deltaBuilt) {
        return;
    }
    auto columns = std::move(*deltaBuilt);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    // Construct a clean 4-step cascade: peak -> gorge -> coastal mouth (wet, surrounded by deeper ocean cells).
    // All other neighbors of gorgeCell are higher land so gorgeCell drains strictly into mouthCell.
    const std::uint32_t peakCell = 0U;
    const std::uint32_t gorgeCell = grid.cellNeighborIndices[peakCell][0U];
    std::uint32_t mouthCell = cellCount;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[gorgeCell]; ++slot) {
        const std::uint32_t candidate = grid.cellNeighborIndices[gorgeCell][slot];
        if (candidate != peakCell) {
            mouthCell = candidate;
            break;
        }
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        setColumnCrustMassAndTemperature(columns, cellIndex, 7'000.0, 0.0, 0.0, 450.0, 290.0);
        columns.waterMassKilograms[cellIndex] = 2'500.0 * std::max(grid.cellAreasSquareMeters[cellIndex], 1.0) *
                                                planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        columns.brittleDamage[cellIndex] = 0.0;
    }
    // Keep all non-mouth neighbors of gorgeCell as dry valley walls so gorgeCell drains solely into mouthCell.
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[gorgeCell]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[gorgeCell][slot];
        if (neighbor != mouthCell) {
            setColumnCrustMassAndTemperature(columns, neighbor, 7'000.0, 30'000.0, 0.0, 450.0, 290.0);
            columns.waterMassKilograms[neighbor] = 0.0;
        }
    }
    setColumnCrustMassAndTemperature(columns, peakCell, 7'000.0, 38'000.0, 0.0, 450.0, 290.0);
    setColumnCrustMassAndTemperature(columns, gorgeCell, 7'000.0, 22'000.0, 0.0, 450.0, 290.0);
    columns.waterMassKilograms[peakCell] = 0.0;
    columns.waterMassKilograms[gorgeCell] = 0.0;
    // Make mouthCell slightly shallower than its surrounding ocean neighbors so 40% fans onto deeper wet shelf cells.
    setColumnCrustMassAndTemperature(columns, mouthCell, 9'000.0, 0.0, 0.0, 450.0, 290.0);
    planetColumns::computeColumnIsostasy(columns);

    const double mouthMassBefore = columns.basaltMassKilograms[mouthCell] + columns.felsicMassKilograms[mouthCell];
    double adjacentWetMassBefore = 0.0;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[mouthCell]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[mouthCell][slot];
        if (columns.waterMassKilograms[neighbor] > 0.0) {
            adjacentWetMassBefore += columns.basaltMassKilograms[neighbor] + columns.felsicMassKilograms[neighbor];
        }
    }
    const auto climate = buildUniformClimateContext(cellCount, 1.5 / chronology::secondsPerJulianYear,
                                                    0.4 / chronology::secondsPerJulianYear);
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto stepBalanceBefore = planetColumns::computePlanetColumnBalance(columns);
    auto fluvialSummary = columnErosion::evolveColumnSurfaceErosion(columns, interval, climate, {});
    requireSimulationCondition(failures,
                               fluvialSummary.has_value() && fluvialSummary->fluvialTransportedCrustMassKilograms > 0.0,
                               "Fluvial cascade actively incises highland and delivers delta sediment");
    const double mouthMassGain =
        (columns.basaltMassKilograms[mouthCell] + columns.felsicMassKilograms[mouthCell]) - mouthMassBefore;
    double adjacentWetMassGain = 0.0;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[mouthCell]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[mouthCell][slot];
        if (columns.waterMassKilograms[neighbor] > 0.0) {
            adjacentWetMassGain += columns.basaltMassKilograms[neighbor] + columns.felsicMassKilograms[neighbor];
        }
    }
    adjacentWetMassGain -= adjacentWetMassBefore;
    requireSimulationCondition(failures, mouthMassGain > 0.0 && adjacentWetMassGain > 0.0,
                               "Coastal river mouth deposits sediment on both mouth column and deeper wet shelf fan");
    auto verified = planetColumns::verifyPlanetColumnStepFromBalance(stepBalanceBefore, columns);
    requireSimulationCondition(failures, verified.has_value(),
                               "River-mouth delta deposition passes exact PlanetColumnBalance closure");

    // 3. Consolidated 500 m silicate bedrock floor prevents over-erosion of thin crust.
    auto thinBuilt = buildSyntheticContinentAndOceanPlanet(3U, false, 290.0, false);
    if (thinBuilt) {
        auto thinColumns = std::move(*thinBuilt);
        const std::uint32_t thinCount = thinColumns.columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < thinCount; ++cellIndex) {
            setColumnCrustMassAndTemperature(thinColumns, cellIndex, cellIndex == 0U ? 450.0 : 300.0, 0.0, 0.0, 450.0,
                                             290.0);
            thinColumns.waterMassKilograms[cellIndex] = 0.0;
        }
        planetColumns::computeColumnIsostasy(thinColumns);
        const auto thinClimate = buildUniformClimateContext(thinCount, 2.0 / chronology::secondsPerJulianYear,
                                                            0.3 / chronology::secondsPerJulianYear);
        auto thinSummary = columnErosion::evolveColumnSurfaceErosion(thinColumns, interval, thinClimate, {});
        requireSimulationCondition(failures,
                                   thinSummary.has_value() && thinSummary->transportedCrustMassKilograms == 0.0,
                                   "Consolidated 500 m silicate bedrock floor yields exact 0.0 fluvial erosion");
    }
}

void checkCoastalSelectivityAndBoundaryWaveParity(int& failures) {
    auto built = buildSyntheticContinentAndOceanPlanet(4U, true, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "Coastal selectivity planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Verify evaluateCoastalOceanWindAndFetch matches evaluatePlanetaryOceanWindAndFetch bit-for-bit on coastal
    // cells.
    const double elapsedSeconds = 1.0e16;
    const auto fullWaves = columnHydrosphere::evaluatePlanetaryOceanWindAndFetch(columns, elapsedSeconds, nullptr);
    const auto coastalWaves = columnHydrosphere::evaluateCoastalOceanWindAndFetch(columns, elapsedSeconds, nullptr);
    bool coastalMatchesFullBitwise = coastalWaves.hasAnyWindWaves == fullWaves.hasAnyWindWaves;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(columns.waterMassKilograms[cellIndex] > 0.0)) {
            continue;
        }
        bool adjacentToDry = false;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = grid.cellNeighborIndices[cellIndex][slot];
            if (neighbor < cellCount && !(columns.waterMassKilograms[neighbor] > 0.0)) {
                adjacentToDry = true;
                break;
            }
        }
        if (adjacentToDry) {
            const auto& fullSample = fullWaves.columnSamples[cellIndex];
            const auto& coastalSample = coastalWaves.columnSamples[cellIndex];
            coastalMatchesFullBitwise &=
                (fullSample.significantWaveHeightMeters == coastalSample.significantWaveHeightMeters &&
                 fullSample.peakWavePeriodSeconds == coastalSample.peakWavePeriodSeconds &&
                 fullSample.dominantWaveDirectionX == coastalSample.dominantWaveDirectionX &&
                 fullSample.dominantWaveDirectionY == coastalSample.dominantWaveDirectionY &&
                 fullSample.dominantWaveDirectionZ == coastalSample.dominantWaveDirectionZ);
        }
    }
    requireSimulationCondition(failures, coastalMatchesFullBitwise,
                               "Boundary-only coastal wave helper matches full ocean wave field bit-for-bit on coasts");

    // 2. Run coastal abrasion alone (invalid climate context -> fluvial skipped) and check suture vs keel + windward vs
    // leeward.
    std::vector<double> silicateMassBefore(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        silicateMassBefore[cellIndex] = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
    }
    const columnHydrosphere::HydrosphereErosionClimateContext emptyClimate{};
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    auto summary = columnErosion::evolveColumnSurfaceErosion(columns, interval, emptyClimate, {});
    requireSimulationCondition(failures,
                               summary.has_value() && summary->coastalTransportedCrustMassKilograms > 0.0 &&
                                   summary->fluvialTransportedCrustMassKilograms == 0.0,
                               "Coastal wave abrasion activates cleanly on open-ocean rocky coastlines");

    double sutureLossSum = 0.0;
    std::uint32_t sutureCount = 0U;
    double keelLossSum = 0.0;
    std::uint32_t keelCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        const double massLoss = silicateMassBefore[cellIndex] -
                                (columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex]);
        if (!(massLoss > 0.0)) {
            continue;
        }
        if (columns.brittleDamage[cellIndex] > 0.5) {
            sutureLossSum += massLoss;
            ++sutureCount;
        } else if (columns.cratonicKeelThicknessMeters[cellIndex] > 50'000.0) {
            keelLossSum += massLoss;
            ++keelCount;
        }
    }
    const double meanSutureLoss = sutureCount > 0U ? (sutureLossSum / static_cast<double>(sutureCount)) : 0.0;
    const double meanKeelLoss = keelCount > 0U ? (keelLossSum / static_cast<double>(keelCount)) : 0.0;
    requireSimulationCondition(
        failures, sutureCount > 0U && keelCount > 0U && meanSutureLoss > 15.0 * meanKeelLoss,
        "Coastal wave abrasion carves damaged tectonic sutures > 15x faster than cratonic keels");

    // 3. Windward vs leeward coast selectivity under uniform eastward wind (uniformInsolationControl = true).
    auto windBuilt = buildSyntheticContinentAndOceanPlanet(4U, true, 290.0, false);
    if (windBuilt) {
        auto windColumns = std::move(*windBuilt);
        windColumns.parameters.uniformInsolationControl = true;
        std::vector<double> beforeMass(windColumns.columnCount(), 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < windColumns.columnCount(); ++cellIndex) {
            beforeMass[cellIndex] =
                windColumns.basaltMassKilograms[cellIndex] + windColumns.felsicMassKilograms[cellIndex];
        }
        auto windSummary = columnErosion::evolveColumnSurfaceErosion(windColumns, interval, emptyClimate, {});
        double westWindwardLoss = 0.0;
        double eastLeewardLoss = 0.0;
        const auto& windGrid = *windColumns.grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < windColumns.columnCount(); ++cellIndex) {
            if (windColumns.waterMassKilograms[cellIndex] > 0.0) {
                continue;
            }
            const double massLoss = beforeMass[cellIndex] - (windColumns.basaltMassKilograms[cellIndex] +
                                                             windColumns.felsicMassKilograms[cellIndex]);
            if (massLoss > 0.0) {
                // Continent sits around +X; eastward wind (+east tangent at +X is -Z) strikes the +Z side windward
                // and blows offshore on the -Z side leeward.
                if (windGrid.cellDirections[cellIndex].coordinateZ > 0.1) {
                    westWindwardLoss += massLoss;
                } else if (windGrid.cellDirections[cellIndex].coordinateZ < -0.1) {
                    eastLeewardLoss += massLoss;
                }
            }
        }
        requireSimulationCondition(
            failures, windSummary.has_value() && westWindwardLoss > 2.0 * eastLeewardLoss && eastLeewardLoss > 0.0,
            "Windward ocean coast erodes > 2x faster than leeward coast under prevailing winds");
    }

    // 4. Shallow shelf (< 5 m) self-damps coastal wave abrasion to exact 0.0.
    auto shallowBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 290.0, true);
    if (shallowBuilt) {
        auto shallowColumns = std::move(*shallowBuilt);
        for (std::uint32_t cellIndex = 0U; cellIndex < shallowColumns.columnCount(); ++cellIndex) {
            if (shallowColumns.waterMassKilograms[cellIndex] > 0.0) {
                shallowColumns.waterMassKilograms[cellIndex] =
                    3.0 * std::max(shallowColumns.grid->cellAreasSquareMeters[cellIndex], 1.0) *
                    planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            }
        }
        planetColumns::computeColumnIsostasy(shallowColumns);
        auto shallowSummary = columnErosion::evolveColumnSurfaceErosion(shallowColumns, interval, emptyClimate, {});
        requireSimulationCondition(
            failures, shallowSummary.has_value() && shallowSummary->coastalTransportedCrustMassKilograms == 0.0,
            "Anderson shallow shelf (< 5 m depth) self-damps coastal wave abrasion to exact 0.0");
    }
}

void checkExactConservationAndBitwiseParity(int& failures) {
    auto built = buildSyntheticContinentAndOceanPlanet(4U, true, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "Conservation and parity test planet initializes");
    if (!built) {
        return;
    }
    auto singleThread = std::move(*built);
    auto multiThread = singleThread;
    const auto climate = buildUniformClimateContext(singleThread.columnCount(), 1.4 / chronology::secondsPerJulianYear,
                                                    0.5 / chronology::secondsPerJulianYear);
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };

    const auto beforeBalance = planetColumns::computePlanetColumnBalance(singleThread);
    const auto beforeIron = singleThread.surfaceIronMassKilograms;
    const auto beforeKeel = singleThread.cratonicKeelThicknessMeters;
    const auto beforeRelaxed = singleThread.relaxedCrustalMassPerAreaKilogramsPerSquareMeter;

    world::CompensatedSum basaltBeforeSum{};
    world::CompensatedSum felsicBeforeSum{};
    world::CompensatedSum energyBeforeSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < singleThread.columnCount(); ++cellIndex) {
        world::accumulate(basaltBeforeSum, singleThread.basaltMassKilograms[cellIndex]);
        world::accumulate(felsicBeforeSum, singleThread.felsicMassKilograms[cellIndex]);
        world::accumulate(energyBeforeSum, singleThread.crustInternalEnergyJoules[cellIndex]);
    }

    core::WorkQueue workQueue(4U);
    auto singleSummary = columnErosion::evolveColumnSurfaceErosion(singleThread, interval, climate, {}, nullptr);
    auto multiSummary = columnErosion::evolveColumnSurfaceErosion(multiThread, interval, climate, {}, &workQueue);
    requireSimulationCondition(failures,
                               singleSummary.has_value() && multiSummary.has_value() &&
                                   singleSummary->fluvialTransportedCrustMassKilograms > 0.0 &&
                                   singleSummary->coastalTransportedCrustMassKilograms > 0.0,
                               "Combined fluvial + coastal erosion executes actively on 1T and 4T");
    if (!singleSummary || !multiSummary) {
        return;
    }

    world::CompensatedSum basaltAfterSum{};
    world::CompensatedSum felsicAfterSum{};
    world::CompensatedSum energyAfterSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < singleThread.columnCount(); ++cellIndex) {
        world::accumulate(basaltAfterSum, singleThread.basaltMassKilograms[cellIndex]);
        world::accumulate(felsicAfterSum, singleThread.felsicMassKilograms[cellIndex]);
        world::accumulate(energyAfterSum, singleThread.crustInternalEnergyJoules[cellIndex]);
    }
    const double basaltRelativeResidual = std::abs(world::combined(basaltAfterSum) - world::combined(basaltBeforeSum)) /
                                          std::max(world::combined(basaltBeforeSum), 1.0);
    const double felsicRelativeResidual = std::abs(world::combined(felsicAfterSum) - world::combined(felsicBeforeSum)) /
                                          std::max(world::combined(felsicBeforeSum), 1.0);
    const double energyRelativeResidual = std::abs(world::combined(energyAfterSum) - world::combined(energyBeforeSum)) /
                                          std::max(world::combined(energyBeforeSum), 1.0);
    requireSimulationCondition(failures,
                               basaltRelativeResidual < 1.0e-14 && felsicRelativeResidual < 1.0e-14 &&
                                   energyRelativeResidual < 1.0e-14,
                               "Fluvial + coastal erosion conserves basalt, felsic, and crustal energy to < 1e-14");

    const bool untouchedFieldsEqual =
        std::memcmp(beforeIron.data(), singleThread.surfaceIronMassKilograms.data(),
                    beforeIron.size() * sizeof(double)) == 0 &&
        std::memcmp(beforeKeel.data(), singleThread.cratonicKeelThicknessMeters.data(),
                    beforeKeel.size() * sizeof(double)) == 0 &&
        std::memcmp(beforeRelaxed.data(), singleThread.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.data(),
                    beforeRelaxed.size() * sizeof(double)) == 0;
    requireSimulationCondition(failures, untouchedFieldsEqual,
                               "Erosion preserves surfaceIron, cratonicKeel, and relaxedCrustalMass bit-for-bit");

    auto stepVerified = planetColumns::verifyPlanetColumnStepFromBalance(beforeBalance, singleThread);
    requireSimulationCondition(failures, stepVerified.has_value(),
                               "Combined fluvial + coastal erosion passes verifyPlanetColumnStepFromBalance");

    const bool exactBitwiseParity =
        singleSummary->fluvialTransportedCrustMassKilograms == multiSummary->fluvialTransportedCrustMassKilograms &&
        singleSummary->coastalTransportedCrustMassKilograms == multiSummary->coastalTransportedCrustMassKilograms &&
        singleSummary->activeFluvialColumnCount == multiSummary->activeFluvialColumnCount &&
        singleSummary->activeCoastalEdgeCount == multiSummary->activeCoastalEdgeCount &&
        std::memcmp(singleThread.basaltMassKilograms.data(), multiThread.basaltMassKilograms.data(),
                    singleThread.basaltMassKilograms.size() * sizeof(double)) == 0 &&
        std::memcmp(singleThread.felsicMassKilograms.data(), multiThread.felsicMassKilograms.data(),
                    singleThread.felsicMassKilograms.size() * sizeof(double)) == 0 &&
        std::memcmp(singleThread.crustInternalEnergyJoules.data(), multiThread.crustInternalEnergyJoules.data(),
                    singleThread.crustInternalEnergyJoules.size() * sizeof(double)) == 0 &&
        std::memcmp(singleThread.crustTemperatureKelvin.data(), multiThread.crustTemperatureKelvin.data(),
                    singleThread.crustTemperatureKelvin.size() * sizeof(double)) == 0 &&
        std::memcmp(singleThread.surfaceLiquidFraction.data(), multiThread.surfaceLiquidFraction.data(),
                    singleThread.surfaceLiquidFraction.size() * sizeof(double)) == 0 &&
        std::memcmp(singleThread.elevationMeters.data(), multiThread.elevationMeters.data(),
                    singleThread.elevationMeters.size() * sizeof(double)) == 0;
    requireSimulationCondition(failures, exactBitwiseParity,
                               "Fluvial + coastal erosion achieves exact 1T == 4T bitwise parity (memcmp == 0)");

    if (currentTest.verbose) {
        std::printf("  [Conservation] dBasalt=%.2e dFelsic=%.2e dEnergy=%.2e | fluvial=%.3e kg coastal=%.3e kg\n",
                    basaltRelativeResidual, felsicRelativeResidual, energyRelativeResidual,
                    singleSummary->fluvialTransportedCrustMassKilograms,
                    singleSummary->coastalTransportedCrustMassKilograms);
    }
}

void checkZeroInvarianceControls(int& failures) {
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };

    // 1. Dry waterless planet.
    if (auto dryBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 290.0, true)) {
        auto dryColumns = std::move(*dryBuilt);
        std::fill(dryColumns.waterMassKilograms.begin(), dryColumns.waterMassKilograms.end(), 0.0);
        planetColumns::computeColumnIsostasy(dryColumns);
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        auto hydrosphereResult =
            columnHydrosphere::evolveColumnHydrosphere(dryColumns, interval, {}, nullptr, true, &climate);
        auto erosion = columnErosion::evolveColumnSurfaceErosion(dryColumns, interval, climate, {});
        requireSimulationCondition(failures,
                                   hydrosphereResult.has_value() && !climate.valid && erosion.has_value() &&
                                       erosion->transportedCrustMassKilograms == 0.0,
                                   "Dry waterless planet produces exact 0.0 fluvial and coastal erosion");
    }

    // 2. Vacuum planet (!enableAtmosphere).
    if (auto vacuumBuilt = buildSyntheticContinentAndOceanPlanet(3U, false, 290.0, true)) {
        auto vacuumColumns = std::move(*vacuumBuilt);
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        auto hydrosphereResult =
            columnHydrosphere::evolveColumnHydrosphere(vacuumColumns, interval, {}, nullptr, true, &climate);
        auto erosion = columnErosion::evolveColumnSurfaceErosion(vacuumColumns, interval, climate, {});
        requireSimulationCondition(failures,
                                   hydrosphereResult.has_value() && !climate.valid && erosion.has_value() &&
                                       erosion->transportedCrustMassKilograms == 0.0,
                                   "Vacuum planet (!enableAtmosphere) produces exact 0.0 fluvial and coastal erosion");
    }

    // 3. Molten magma ocean (surfaceLiquidFraction = 0.80 > 0.44).
    if (auto moltenBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 1800.0, true)) {
        auto moltenColumns = std::move(*moltenBuilt);
        for (std::uint32_t cellIndex = 0U; cellIndex < moltenColumns.columnCount(); ++cellIndex) {
            setColumnCrustMassAndTemperature(moltenColumns, cellIndex, 7'000.0,
                                             moltenColumns.felsicThicknessMeters[cellIndex], 0.0, 1800.0, 1800.0);
        }
        planetColumns::computeColumnIsostasy(moltenColumns);
        const auto fakeClimate =
            buildUniformClimateContext(moltenColumns.columnCount(), 1.0 / chronology::secondsPerJulianYear,
                                       0.5 / chronology::secondsPerJulianYear);
        auto erosion = columnErosion::evolveColumnSurfaceErosion(moltenColumns, interval, fakeClimate, {});
        requireSimulationCondition(failures, erosion.has_value() && erosion->transportedCrustMassKilograms == 0.0,
                                   "Molten magma ocean (phi > 0.44) produces exact 0.0 fluvial and coastal erosion");
    }

    // 4. Frozen planet (T = 240 K < 260 K, pack ice cover 0.95).
    if (auto frozenBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 240.0, true)) {
        auto frozenColumns = std::move(*frozenBuilt);
        for (std::uint32_t cellIndex = 0U; cellIndex < frozenColumns.columnCount(); ++cellIndex) {
            if (frozenColumns.waterMassKilograms[cellIndex] > 0.0) {
                frozenColumns.surfaceIceMassKilograms[cellIndex] = 0.5 * frozenColumns.waterMassKilograms[cellIndex];
                frozenColumns.surfaceIceFraction[cellIndex] = 0.95;
            }
        }
        const auto climate =
            buildUniformClimateContext(frozenColumns.columnCount(), 1.0 / chronology::secondsPerJulianYear,
                                       0.1 / chronology::secondsPerJulianYear);
        auto erosion = columnErosion::evolveColumnSurfaceErosion(frozenColumns, interval, climate, {});
        requireSimulationCondition(failures, erosion.has_value() && erosion->transportedCrustMassKilograms == 0.0,
                                   "Frozen planet (T < 260 K, pack ice >= 0.85) produces exact 0.0 erosion");
    }

    // 5. Uniform flat sphere (seed = 0, mixingAmplitude = 0, uniformInsolationControl = true).
    planetColumns::PlanetParameters flatParameters{};
    flatParameters.seed = 0U;
    flatParameters.subdivisionLevel = 3U;
    flatParameters.mixingAmplitude = 0.0;
    flatParameters.initialPotentialTemperatureKelvin = 1200.0;
    flatParameters.uniformInsolationControl = true;
    flatParameters.enableBolideBombardment = false;
    flatParameters.enableAtmosphere = true;
    if (auto flatInitialized = planetEvolution::initializePlanetColumns(flatParameters)) {
        auto flatColumns = std::move(*flatInitialized);
        for (std::uint32_t cellIndex = 0U; cellIndex < flatColumns.columnCount(); ++cellIndex) {
            setColumnCrustMassAndTemperature(flatColumns, cellIndex, 7'000.0, 0.0, 0.0, 450.0, 290.0);
        }
        planetColumns::computeColumnIsostasy(flatColumns);
        const auto climate = buildUniformClimateContext(
            flatColumns.columnCount(), 1.0 / chronology::secondsPerJulianYear, 0.4 / chronology::secondsPerJulianYear);
        auto erosion = columnErosion::evolveColumnSurfaceErosion(flatColumns, interval, climate, {});
        requireSimulationCondition(failures, erosion.has_value() && erosion->transportedCrustMassKilograms == 0.0,
                                   "Uniform flat sphere produces exact 0.0 fluvial and coastal erosion");
    }
}

void checkCoupledCoastlineRuggednessAndOverhead(int& failures) {
    // 1. Coupled multi-step evolution of a differentiated continent with damaged sutures and intact cratonic keels:
    //    verify coastline isoperimetric ruggedness P^2 / (4*pi*A) increases measurably vs erosion-disabled control
    //    while bimodal continental relief is preserved and step conservation closes cleanly.
    auto built = buildSyntheticContinentAndOceanPlanet(4U, true, 288.0, true);
    requireSimulationCondition(failures, built.has_value(), "Coupled coastline evolution planet initializes");
    if (!built) {
        return;
    }
    auto initialColumns = std::move(*built);
    // Keep the cold-mantle (1200 K, non-volcanic) synthetic ocean planet in the temperate liquid-water regime (~288 K)
    // across 300 Myr without crossing either Snowball freezing or a moist runaway greenhouse.
    initialColumns.parameters.presentSolarConstantWattsPerSquareMeter = 1'680.0;
    const auto& grid = *initialColumns.grid;
    // Place localized coastal suture embayments (3 alternating damaged rifts vs intact cratonic headlands) around the
    // circular continental perimeter so selective coastal wave abrasion and valley incision indent real bays/gulfs.
    for (std::uint32_t cellIndex = 0U; cellIndex < initialColumns.columnCount(); ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        if (direction.coordinateX <= 0.55) {
            continue;
        }
        const double azimuth = std::atan2(direction.coordinateZ, direction.coordinateY);
        const double lobeSignal = std::cos(3.0 * azimuth);
        const double radialFraction = std::clamp((direction.coordinateX - 0.55) / 0.45, 0.0, 1.0);
        // Realistic low coastal plains (~200-400 m freeboard) rising toward inland highlands.
        const double felsicThickness = 10'000.0 + 22'000.0 * radialFraction;
        setColumnCrustMassAndTemperature(initialColumns, cellIndex, 7'000.0, felsicThickness, 0.0, 450.0, 288.0);
        if (lobeSignal > 0.15) {
            initialColumns.brittleDamage[cellIndex] = 0.90;
            initialColumns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
            initialColumns.lithosphereFabric[cellIndex] = 0.70;
        } else {
            initialColumns.brittleDamage[cellIndex] = 0.0;
            initialColumns.cratonicKeelThicknessMeters[cellIndex] = 110'000.0;
            initialColumns.lithosphereFabric[cellIndex] = -0.60;
        }
    }
    planetColumns::computeColumnIsostasy(initialColumns);
    {
        const time::PhysicalInterval equilibriumInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{1},
        };
        auto equilibrated =
            columnHydrosphere::evolveColumnHydrosphere(initialColumns, equilibriumInterval, {}, nullptr, false);
        requireSimulationCondition(failures, equilibrated.has_value(), "Initial shoreline hydrosphere equilibrates");
    }

    auto erodedState = initialColumns;
    auto controlState = initialColumns;
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs erodedInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const planetEvolution::PlanetStepInputs controlInputs{.workQueue = &workQueue, .enableSurfaceErosion = false};

    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const auto initialMetrics = computeCoastlineAndHypsometryMetrics(initialColumns);
    double totalErodedMilliseconds = 0.0;
    double totalControlMilliseconds = 0.0;
    double totalErosionMassKilograms = 0.0;
    constexpr std::uint32_t stepCount = 12U;
    constexpr double stepMillionYears = 25.0;

    for (std::uint32_t stepIndex = 0U; stepIndex < stepCount; ++stepIndex) {
        const time::PhysicalInterval stepInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                (4000.0 + static_cast<double>(stepIndex) * stepMillionYears) * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepMillionYears * secondsPerMillionYears)},
        };
        const auto startControl = std::chrono::steady_clock::now();
        auto controlResult = planetEvolution::advancePlanetColumns(controlState, stepInterval, controlInputs);
        totalControlMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startControl).count();

        const auto startEroded = std::chrono::steady_clock::now();
        auto erodedResult = planetEvolution::advancePlanetColumns(erodedState, stepInterval, erodedInputs);
        totalErodedMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startEroded).count();

        requireSimulationCondition(failures, controlResult.has_value() && erodedResult.has_value(),
                                   "Coupled erosion and control planet steps succeed with exact balance closure");
        if (!controlResult || !erodedResult) {
            return;
        }
        totalErosionMassKilograms += erodedResult->erosion.transportedCrustMassKilograms;
        controlState = std::move(controlResult->columns);
        erodedState = std::move(erodedResult->columns);
    }

    const auto erodedMetrics = computeCoastlineAndHypsometryMetrics(erodedState);
    const auto controlMetrics = computeCoastlineAndHypsometryMetrics(controlState);
    const double reliefEroded = erodedMetrics.maximumElevationMeters - erodedMetrics.minimumElevationMeters;

    requireSimulationCondition(failures, totalErosionMassKilograms > 0.0,
                               "Coupled advancePlanetColumns transports crustal mass through surface erosion");
    requireSimulationCondition(failures,
                               erodedMetrics.dryLandAreaFraction > 0.10 && erodedMetrics.dryLandAreaFraction < 0.45 &&
                                   reliefEroded > 2'500.0,
                               "Deep-time erosion preserves bimodal continental elevation and dry landmass");
    requireSimulationCondition(
        failures, erodedMetrics.sphericalIsoperimetricRuggedness > controlMetrics.sphericalIsoperimetricRuggedness,
        "Surface erosion increases coastline isoperimetric ruggedness P^2/(4*pi*A) over control");

    // Verify exact 1T == 4T bitwise parity on a full coupled advancePlanetColumns step with active surface erosion.
    const time::PhysicalInterval coupledParityInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4300.0 * secondsPerMillionYears)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0 * secondsPerMillionYears)},
    };
    const planetEvolution::PlanetStepInputs singleThreadInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
    auto coupledSingle = planetEvolution::advancePlanetColumns(erodedState, coupledParityInterval, singleThreadInputs);
    auto coupledMulti = planetEvolution::advancePlanetColumns(erodedState, coupledParityInterval, erodedInputs);
    requireSimulationCondition(
        failures,
        coupledSingle.has_value() && coupledMulti.has_value() &&
            coupledSingle->erosion.transportedCrustMassKilograms > 0.0 &&
            std::memcmp(coupledSingle->columns.basaltMassKilograms.data(),
                        coupledMulti->columns.basaltMassKilograms.data(),
                        coupledSingle->columns.basaltMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(coupledSingle->columns.felsicMassKilograms.data(),
                        coupledMulti->columns.felsicMassKilograms.data(),
                        coupledSingle->columns.felsicMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(coupledSingle->columns.crustInternalEnergyJoules.data(),
                        coupledMulti->columns.crustInternalEnergyJoules.data(),
                        coupledSingle->columns.crustInternalEnergyJoules.size() * sizeof(double)) == 0 &&
            std::memcmp(coupledSingle->columns.elevationMeters.data(), coupledMulti->columns.elevationMeters.data(),
                        coupledSingle->columns.elevationMeters.size() * sizeof(double)) == 0,
        "Coupled advancePlanetColumns with active surface erosion achieves exact 1T == 4T parity");

    // 2. Direct L5 wall-clock step-time overhead check (< 5% of coupled step).
    if (auto levelFiveBuilt = buildSyntheticContinentAndOceanPlanet(5U, true, 288.0, true)) {
        auto levelFiveState = std::move(*levelFiveBuilt);
        const time::PhysicalInterval levelFiveInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(2000.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0 * secondsPerMillionYears)},
        };
        // Warm up caches once before timing.
        auto warmupControl = planetEvolution::advancePlanetColumns(levelFiveState, levelFiveInterval, controlInputs);
        auto warmupEroded = planetEvolution::advancePlanetColumns(levelFiveState, levelFiveInterval, erodedInputs);
        requireSimulationCondition(failures, warmupControl.has_value() && warmupEroded.has_value(),
                                   "L5 coupled step warm-up succeeds for erosion ON and OFF");

        const auto controlBegin = std::chrono::steady_clock::now();
        auto timedControl = planetEvolution::advancePlanetColumns(levelFiveState, levelFiveInterval, controlInputs);
        const double levelFiveControlMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - controlBegin).count();

        const auto erodedBegin = std::chrono::steady_clock::now();
        auto timedEroded = planetEvolution::advancePlanetColumns(levelFiveState, levelFiveInterval, erodedInputs);
        const double levelFiveErodedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - erodedBegin).count();

        // Also measure standalone evolveColumnSurfaceErosion time directly on L5.
        columnHydrosphere::HydrosphereErosionClimateContext levelFiveClimate{};
        static_cast<void>(columnHydrosphere::evolveColumnHydrosphere(levelFiveState, levelFiveInterval, {}, &workQueue,
                                                                     true, &levelFiveClimate));
        const auto standaloneBegin = std::chrono::steady_clock::now();
        auto standaloneResult = columnErosion::evolveColumnSurfaceErosion(levelFiveState, levelFiveInterval,
                                                                          levelFiveClimate, {}, &workQueue);
        const double standaloneErosionMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - standaloneBegin).count();
        const double overheadPercent = levelFiveControlMilliseconds > 0.0
                                           ? (100.0 * standaloneErosionMilliseconds / levelFiveControlMilliseconds)
                                           : 0.0;
        requireSimulationCondition(failures,
                                   timedControl.has_value() && timedEroded.has_value() &&
                                       standaloneResult.has_value() && overheadPercent < 5.0,
                                   "L5 surface erosion runtime overhead stays strictly < 5% of coupled step time");
        if (currentTest.verbose) {
            std::printf(
                "  [Coastline 300 Myr L4] ruggedness: init=%.3f control=%.3f eroded=%.3f | dryArea=%.1f%% "
                "elev=[%.0f..%.0f] m | Tsurf=%.1f K Psurf=%.0f Pa ice=%.2f mass=%.3e kg | L4 off=%.1f ms on=%.1f ms\n",
                initialMetrics.sphericalIsoperimetricRuggedness, controlMetrics.sphericalIsoperimetricRuggedness,
                erodedMetrics.sphericalIsoperimetricRuggedness, 100.0 * erodedMetrics.dryLandAreaFraction,
                erodedMetrics.minimumElevationMeters, erodedMetrics.maximumElevationMeters,
                planetColumns::computePlanetColumnBalance(erodedState).meanSurfaceTemperatureKelvin,
                erodedState.atmosphere.surfacePressurePascals, erodedState.surfaceIceFraction[0U],
                totalErosionMassKilograms, totalControlMilliseconds, totalErodedMilliseconds);
            std::printf("  [L5 5 Myr timing] coupledOff=%.2f ms coupledOn=%.2f ms standaloneErosion=%.3f ms "
                        "(overhead=%.2f%%)\n",
                        levelFiveControlMilliseconds, levelFiveErodedMilliseconds, standaloneErosionMilliseconds,
                        overheadPercent);
        }
    }
}

void checkSedimentProvenanceCoastalPeninsulaAndFluvialSpillover(int& failures) {
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double secondsPerMillionYears = 1.0e6 * secondsPerYear;
    core::WorkQueue workQueue(4U);

    // 1. Sediment provenance preservation (SIM-PHYS-05): re-eroding felsic river sediment resting on 7 km basaltic
    //    crust MUST preserve its felsic composition rather than transmuting ~95% into basalt from underlying bedrock.
    if (auto provenanceBuilt = buildSyntheticContinentAndOceanPlanet(2U, true, 290.0, false)) {
        auto columns = std::move(*provenanceBuilt);
        const auto& grid = *columns.grid;
        const std::uint32_t cellCount = columns.columnCount();
        constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        const std::uint32_t sedimentHostCell = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool isHost = (cellIndex == sedimentHostCell);
            // Put 400 m of felsic river sediment over thick 14 km basaltic crust on sedimentHostCell so it floats
            // cleanly above the surrounding 7 km basaltic ocean floor (with 500 m water) via exact Airy isostasy.
            const double basaltMeters = isHost ? 14'000.0 : 7'000.0;
            const double felsicMeters = isHost ? 400.0 : 0.0;
            setColumnCrustMassAndTemperature(columns, cellIndex, basaltMeters, felsicMeters, 0.0, 450.0, 290.0);
            columns.brittleDamage[cellIndex] = isHost ? 0.5 : 0.0;
            columns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
            columns.waterMassKilograms[cellIndex] =
                isHost ? 0.0 : (500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity);
            columns.coarseSiliciclasticMassKilograms[cellIndex] = isHost ? columns.felsicMassKilograms[cellIndex] : 0.0;
            columns.fineSiliciclasticMassKilograms[cellIndex] = 0.0;
            columns.soilRegolithMassKilograms[cellIndex] = 0.0;
            columns.sedimentLithificationFraction[cellIndex] = 0.0;
        }
        planetColumns::computeColumnIsostasy(columns);
        const double basaltBeforeHost = columns.basaltMassKilograms[sedimentHostCell];
        const double felsicBeforeHost = columns.felsicMassKilograms[sedimentHostCell];
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(columns);
        const auto climate = buildUniformClimateContext(cellCount, 0.8 / secondsPerYear, 0.2 / secondsPerYear);
        const time::PhysicalInterval shortInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(0.25 * secondsPerMillionYears)},
        };
        auto erosionResult = columnErosion::evolveColumnSurfaceErosion(columns, shortInterval, climate, {}, nullptr);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(columns);
        const double basaltLostHost = basaltBeforeHost - columns.basaltMassKilograms[sedimentHostCell];
        const double felsicLostHost = felsicBeforeHost - columns.felsicMassKilograms[sedimentHostCell];
        bool allSubPartitionsValid = true;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double cover = columns.coarseSiliciclasticMassKilograms[cellIndex] +
                                 columns.fineSiliciclasticMassKilograms[cellIndex] +
                                 columns.soilRegolithMassKilograms[cellIndex];
            const double silicate = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            if (cover > silicate * (1.0 + 1.0e-12) + 1.0e-6) {
                allSubPartitionsValid = false;
                break;
            }
        }
        const double basaltDrift = std::abs(afterBalance.basaltMassKilograms - beforeBalance.basaltMassKilograms) /
                                   std::max(beforeBalance.basaltMassKilograms, 1.0);
        const double felsicDrift = std::abs(afterBalance.felsicMassKilograms - beforeBalance.felsicMassKilograms) /
                                   std::max(beforeBalance.felsicMassKilograms, 1.0);
        const double energyDrift =
            std::abs(afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) /
            std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
        if (currentTest.verbose) {
            std::printf("  [Provenance] fLost=%.3e (of %.3e) bLost=%.3e subPart=%d dB=%.2e dF=%.2e dE=%.2e\n",
                        felsicLostHost, felsicBeforeHost, basaltLostHost, allSubPartitionsValid ? 1 : 0, basaltDrift,
                        felsicDrift, energyDrift);
        }
        requireSimulationCondition(
            failures,
            erosionResult.has_value() && felsicLostHost > 0.0 && felsicLostHost < felsicBeforeHost &&
                std::abs(basaltLostHost) <= 1.0e-9 * std::max(felsicLostHost, 1.0) && allSubPartitionsValid &&
                basaltDrift < 1.0e-14 && felsicDrift < 1.0e-14 && energyDrift < 1.0e-14,
            "Re-eroding felsic sediment on basalt crust preserves felsic provenance without transmuting to basalt");
    }

    // 2. Coastal peninsula-shaving fix & wave-base floor: an isolated 5-6 wet-edge island/peninsula tip must NOT erode
    //    at runaway 8x multi-edge rate compared to an identical 1 wet-edge bay/coast cell, and wave abrasion must stay
    //    within the shallow wave-cut bench near sea level.
    if (auto coastalBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 290.0, false)) {
        auto columns = std::move(*coastalBuilt);
        const auto& grid = *columns.grid;
        const std::uint32_t cellCount = columns.columnCount();
        constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

        // Place a broad dry landmass on the -X hemisphere and one isolated 1-cell island near (+X, 0, 0) in open ocean.
        std::vector<std::uint8_t> isDry(cellCount, 0U);
        std::uint32_t islandCell = cellCount;
        double bestIslandCoordinateX = -2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            if (direction.coordinateX < -0.20) {
                isDry[cellIndex] = 1U;
            }
            if (direction.coordinateX > bestIslandCoordinateX && std::abs(direction.coordinateY) < 0.25 &&
                grid.cellPolygonVertexCounts[cellIndex] >= 5U) {
                bestIslandCoordinateX = direction.coordinateX;
                islandCell = cellIndex;
            }
        }
        if (islandCell < cellCount) {
            isDry[islandCell] = 1U;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[islandCell];
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[islandCell][neighborSlot];
                if (neighborIndex < cellCount) {
                    isDry[neighborIndex] = 0U;
                }
            }
        }
        // Locate a coastal bay/straight-shore cell on the -X landmass near the equator with EXACTLY 1 wet neighbor.
        std::uint32_t bayCell = cellCount;
        double bestBayAbsoluteLatitude = 2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (isDry[cellIndex] == 0U || cellIndex == islandCell) {
                continue;
            }
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            std::uint32_t wetNeighbors = 0U;
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][neighborSlot];
                if (neighborIndex < cellCount && isDry[neighborIndex] == 0U) {
                    ++wetNeighbors;
                }
            }
            const double absoluteLatitude = std::abs(grid.cellDirections[cellIndex].coordinateY);
            if (wetNeighbors == 1U && absoluteLatitude < bestBayAbsoluteLatitude) {
                bestBayAbsoluteLatitude = absoluteLatitude;
                bayCell = cellIndex;
            }
        }
        requireSimulationCondition(failures, islandCell < cellCount && bayCell < cellCount,
                                   "Located 5-6 wet-edge island cell and 1 wet-edge bay cell for coastal ratio test");
        if (islandCell < cellCount && bayCell < cellCount) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const bool dry = (isDry[cellIndex] != 0U);
                setColumnCrustMassAndTemperature(columns, cellIndex, 7'000.0, dry ? 14'000.0 : 0.0, 0.0, 450.0, 290.0);
                columns.brittleDamage[cellIndex] = 0.0;
                columns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
                columns.waterMassKilograms[cellIndex] =
                    dry ? 0.0 : (2'500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity);
            }
            planetColumns::computeColumnIsostasy(columns);
            // Zero precipitation so strictly coastal wave abrasion acts without fluvial confounding.
            const auto zeroRainClimate = buildUniformClimateContext(cellCount, 0.0, 0.0);
            const time::PhysicalInterval twoMillionYearInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0 * secondsPerMillionYears)},
            };
            const double islandMassBefore =
                columns.basaltMassKilograms[islandCell] + columns.felsicMassKilograms[islandCell];
            const double bayMassBefore = columns.basaltMassKilograms[bayCell] + columns.felsicMassKilograms[bayCell];
            auto coastalResult = columnErosion::evolveColumnSurfaceErosion(columns, twoMillionYearInterval,
                                                                           zeroRainClimate, {}, nullptr);
            const double islandMassAfter =
                columns.basaltMassKilograms[islandCell] + columns.felsicMassKilograms[islandCell];
            const double bayMassAfter = columns.basaltMassKilograms[bayCell] + columns.felsicMassKilograms[bayCell];
            const double islandLossPerArea =
                (islandMassBefore - islandMassAfter) / std::max(grid.cellAreasSquareMeters[islandCell], 1.0);
            const double bayLossPerArea =
                (bayMassBefore - bayMassAfter) / std::max(grid.cellAreasSquareMeters[bayCell], 1.0);
            const double peninsulaToBayRatio = bayLossPerArea > 0.0 ? (islandLossPerArea / bayLossPerArea) : 0.0;
            if (currentTest.verbose) {
                std::printf("  [CoastalRatio] islandLoss=%.3e bayLoss=%.3e ratio=%.3f\n", islandLossPerArea,
                            bayLossPerArea, peninsulaToBayRatio);
            }
            requireSimulationCondition(
                failures,
                coastalResult.has_value() && islandLossPerArea > 0.0 && bayLossPerArea > 0.0 &&
                    peninsulaToBayRatio > 0.30 && peninsulaToBayRatio < 2.50,
                "Normalized coastal wave abrasion prevents runaway 8x multi-edge peninsula/island destruction");

            // Wave-base floor check: long-duration abrasion on a low-freeboard (~60 m) coast never carves below
            // storm wave base (seaLevel - 40 m).
            auto waveBaseColumns = columns;
            const std::uint32_t islandWetNeighbor = grid.cellNeighborIndices[islandCell][0U];
            const double oceanSeaLevel =
                waveBaseColumns.elevationMeters[islandWetNeighbor] +
                waveBaseColumns.waterMassKilograms[islandWetNeighbor] /
                    (std::max(grid.cellAreasSquareMeters[islandWetNeighbor], 1.0) * waterDensity);
            // Solve exact Airy felsic thickness placing islandCell ~60 m above oceanSeaLevel.
            constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
            constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            constexpr double felsicAiryBuoyancy = (mantleDensity - felsicDensity) / mantleDensity;
            const double lowFreeboardFelsicMeters =
                std::max(1'000.0, 14'000.0 - (waveBaseColumns.elevationMeters[islandCell] - (oceanSeaLevel + 60.0)) /
                                                 felsicAiryBuoyancy);
            setColumnCrustMassAndTemperature(waveBaseColumns, islandCell, 7'000.0, lowFreeboardFelsicMeters, 0.0, 450.0,
                                             290.0);
            waveBaseColumns.brittleDamage[islandCell] = 0.85;
            planetColumns::computeColumnIsostasy(waveBaseColumns);
            const double waveBaseElevationBefore = waveBaseColumns.elevationMeters[islandCell];
            const time::PhysicalInterval longCoastalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(50.0 * secondsPerMillionYears)},
            };
            const auto beforeWaveBase = planetColumns::computePlanetColumnBalance(waveBaseColumns);
            auto waveBaseResult = columnErosion::evolveColumnSurfaceErosion(waveBaseColumns, longCoastalInterval,
                                                                            zeroRainClimate, {}, nullptr);
            const auto afterWaveBase = planetColumns::computePlanetColumnBalance(waveBaseColumns);
            const double waveBaseMassDrift =
                std::abs((afterWaveBase.basaltMassKilograms + afterWaveBase.felsicMassKilograms) -
                         (beforeWaveBase.basaltMassKilograms + beforeWaveBase.felsicMassKilograms)) /
                std::max(beforeWaveBase.basaltMassKilograms + beforeWaveBase.felsicMassKilograms, 1.0);
            if (currentTest.verbose) {
                std::printf("  [WaveBase] elev=%.1f->%.1f sea=%.1f floor=%.1f dM=%.2e\n", waveBaseElevationBefore,
                            waveBaseColumns.elevationMeters[islandCell], oceanSeaLevel,
                            oceanSeaLevel - columnErosion::coastalWaveBaseDepthMeters, waveBaseMassDrift);
            }
            requireSimulationCondition(
                failures,
                waveBaseResult.has_value() && waveBaseElevationBefore > oceanSeaLevel + 10.0 &&
                    waveBaseColumns.elevationMeters[islandCell] < waveBaseElevationBefore &&
                    waveBaseColumns.elevationMeters[islandCell] >=
                        oceanSeaLevel - columnErosion::coastalWaveBaseDepthMeters - 5.0 &&
                    waveBaseMassDrift < 1.0e-14,
                "Long-duration coastal wave abrasion respects shallow wave-cut bench floor with < 1e-14 conservation");
        }
    }

    // 3. Fluvial dry-pit spill-over & receiver deposition elevation cap: dry enclosed basins must spill cleanly across
    //    their lowest saddle to downstream cells, and fluvial deposition must never raise a receiver above its donor's
    //    post-incision elevation (zero alluvial/delta spikes or slope inversion) with exact conservation & 1T == 4T.
    if (auto fluvialBuilt = buildSyntheticContinentAndOceanPlanet(3U, true, 290.0, false)) {
        auto singleColumns = std::move(*fluvialBuilt);
        const auto& grid = *singleColumns.grid;
        const std::uint32_t cellCount = singleColumns.columnCount();
        constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

        // Pick a central dry continental pit cell (nearest to (+X, 0, 0)).
        std::uint32_t pitCell = 0U;
        double bestCenterCoordinateX = -2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (grid.cellDirections[cellIndex].coordinateX > bestCenterCoordinateX) {
                bestCenterCoordinateX = grid.cellDirections[cellIndex].coordinateX;
                pitCell = cellIndex;
            }
        }
        const std::uint8_t pitNeighborCount = grid.cellPolygonVertexCounts[pitCell];
        const std::uint32_t saddleCell = grid.cellNeighborIndices[pitCell][0U];
        // Pick a neighbor of pitCell that is NOT adjacent to saddleCell so its steepest descent routes strictly INTO
        // pitCell instead of short-circuiting directly onto saddleCell.
        std::uint32_t highPeakCell = grid.cellNeighborIndices[pitCell][pitNeighborCount > 1U ? 1U : 0U];
        const std::uint8_t saddleCheckCount = grid.cellPolygonVertexCounts[saddleCell];
        for (std::uint8_t candidateSlot = 1U; candidateSlot < pitNeighborCount; ++candidateSlot) {
            const std::uint32_t candidate = grid.cellNeighborIndices[pitCell][candidateSlot];
            bool touchesSaddle = false;
            for (std::uint8_t saddleSlot = 0U; saddleSlot < saddleCheckCount; ++saddleSlot) {
                if (grid.cellNeighborIndices[saddleCell][saddleSlot] == candidate) {
                    touchesSaddle = true;
                    break;
                }
            }
            if (!touchesSaddle) {
                highPeakCell = candidate;
                break;
            }
        }

        // Build concentric dry rim around pitCell with one lower saddleCell opening toward lower plains & ocean.
        std::vector<std::uint8_t> isRim(cellCount, 0U);
        for (std::uint8_t neighborSlot = 0U; neighborSlot < pitNeighborCount; ++neighborSlot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[pitCell][neighborSlot];
            if (neighborIndex < cellCount) {
                isRim[neighborIndex] = 1U;
            }
        }
        // Surround highPeakCell's non-pit neighbors with a higher backwall so highPeakCell's steepest descent drains
        // directly INTO pitCell (filling the pit up to the saddle elevation cap and spilling excess sediment over
        // saddleCell to downstreamCell!).
        std::vector<std::uint8_t> isHighPeakBackwall(cellCount, 0U);
        const std::uint8_t highPeakNeighborCount = grid.cellPolygonVertexCounts[highPeakCell];
        for (std::uint8_t neighborSlot = 0U; neighborSlot < highPeakNeighborCount; ++neighborSlot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[highPeakCell][neighborSlot];
            if (neighborIndex < cellCount && neighborIndex != pitCell && neighborIndex != saddleCell) {
                isHighPeakBackwall[neighborIndex] = 1U;
            }
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double coordinateX = grid.cellDirections[cellIndex].coordinateX;
            const bool isContinent = (coordinateX > 0.35);
            double felsicMeters = 0.0;
            if (cellIndex == pitCell) {
                felsicMeters = 18'000.0; // Enclosed dry topographic pit strictly below saddle rim
            } else if (cellIndex == saddleCell) {
                felsicMeters = 20'000.0; // Lowest saddle outlet on the rim
            } else if (cellIndex == highPeakCell) {
                felsicMeters = 40'000.0; // Tall damaged peak draining strictly into pitCell
            } else if (isHighPeakBackwall[cellIndex] != 0U) {
                felsicMeters = 44'000.0; // High backwall directing highPeakCell strictly into pitCell
            } else if (isRim[cellIndex] != 0U) {
                felsicMeters = 32'000.0; // High rim sealing all other pit walls
            } else if (isContinent) {
                felsicMeters = 10'000.0 + 4'000.0 * std::clamp((coordinateX - 0.35) / 0.65, 0.0, 1.0);
            }
            setColumnCrustMassAndTemperature(singleColumns, cellIndex, 7'000.0, felsicMeters, 0.0, 450.0, 290.0);
            singleColumns.brittleDamage[cellIndex] = (cellIndex == highPeakCell) ? 0.90 : 0.15;
            singleColumns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
            singleColumns.waterMassKilograms[cellIndex] =
                isContinent ? 0.0 : (2'500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity);
        }
        planetColumns::computeColumnIsostasy(singleColumns);
        // Pick a downstream plain neighbor of saddleCell outside the rim to verify spill-over reaches past the saddle.
        std::uint32_t downstreamCell = cellCount;
        const std::uint8_t saddleNeighborCount = grid.cellPolygonVertexCounts[saddleCell];
        for (std::uint8_t neighborSlot = 0U; neighborSlot < saddleNeighborCount; ++neighborSlot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[saddleCell][neighborSlot];
            if (neighborIndex < cellCount && neighborIndex != pitCell && isRim[neighborIndex] == 0U &&
                singleColumns.elevationMeters[neighborIndex] < singleColumns.elevationMeters[saddleCell]) {
                downstreamCell = neighborIndex;
                break;
            }
        }
        requireSimulationCondition(
            failures,
            downstreamCell < cellCount &&
                singleColumns.elevationMeters[pitCell] < singleColumns.elevationMeters[saddleCell] &&
                singleColumns.elevationMeters[saddleCell] < singleColumns.elevationMeters[highPeakCell],
            "Dry enclosed pit sits strictly below its saddle rim and drains toward a lower downstream cell");
        if (downstreamCell < cellCount) {
            auto multiColumns = singleColumns;
            const double pitMassBefore =
                singleColumns.basaltMassKilograms[pitCell] + singleColumns.felsicMassKilograms[pitCell];
            const double saddleMassBefore =
                singleColumns.basaltMassKilograms[saddleCell] + singleColumns.felsicMassKilograms[saddleCell];
            const auto beforeBalance = planetColumns::computePlanetColumnBalance(singleColumns);
            const auto climate = buildUniformClimateContext(cellCount, 1.5 / secondsPerYear, 0.2 / secondsPerYear);
            const time::PhysicalInterval fiveMillionYearInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0 * secondsPerMillionYears)},
            };
            auto singleResult =
                columnErosion::evolveColumnSurfaceErosion(singleColumns, fiveMillionYearInterval, climate, {}, nullptr);
            auto multiResult = columnErosion::evolveColumnSurfaceErosion(multiColumns, fiveMillionYearInterval, climate,
                                                                         {}, &workQueue);
            const auto afterBalance = planetColumns::computePlanetColumnBalance(singleColumns);
            const double pitMassAfter =
                singleColumns.basaltMassKilograms[pitCell] + singleColumns.felsicMassKilograms[pitCell];
            const double saddleMassAfter =
                singleColumns.basaltMassKilograms[saddleCell] + singleColumns.felsicMassKilograms[saddleCell];
            const double basaltDrift = std::abs(afterBalance.basaltMassKilograms - beforeBalance.basaltMassKilograms) /
                                       std::max(beforeBalance.basaltMassKilograms, 1.0);
            const double felsicDrift = std::abs(afterBalance.felsicMassKilograms - beforeBalance.felsicMassKilograms) /
                                       std::max(beforeBalance.felsicMassKilograms, 1.0);
            const double energyDrift =
                std::abs(afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) /
                std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
            const bool exactParity = singleColumns.basaltMassKilograms == multiColumns.basaltMassKilograms &&
                                     singleColumns.felsicMassKilograms == multiColumns.felsicMassKilograms &&
                                     singleColumns.crustInternalEnergyJoules == multiColumns.crustInternalEnergyJoules;
            // Verify pit did not spike above its highPeakCell donor or saddle rim, and saddle spilled downstream.
            const bool pitDidNotInvertSlope =
                singleColumns.elevationMeters[pitCell] <= singleColumns.elevationMeters[highPeakCell] + 1.0 &&
                singleColumns.elevationMeters[pitCell] <= singleColumns.elevationMeters[saddleCell] + 25.0;
            const bool saddleSpilledDownstream =
                (saddleMassAfter != saddleMassBefore) && (pitMassAfter > pitMassBefore);
            if (currentTest.verbose) {
                std::printf("  [FluvialSpill] pitM=%.3e->%.3e saddleM=%.3e->%.3e pitElev=%.1f peakElev=%.1f "
                            "saddleElev=%.1f dB=%.2e dF=%.2e dE=%.2e par=%d\n",
                            pitMassBefore, pitMassAfter, saddleMassBefore, saddleMassAfter,
                            singleColumns.elevationMeters[pitCell], singleColumns.elevationMeters[highPeakCell],
                            singleColumns.elevationMeters[saddleCell], basaltDrift, felsicDrift, energyDrift,
                            exactParity ? 1 : 0);
            }
            requireSimulationCondition(
                failures,
                singleResult.has_value() && multiResult.has_value() && saddleSpilledDownstream &&
                    pitDidNotInvertSlope && basaltDrift < 1.0e-14 && felsicDrift < 1.0e-14 && energyDrift < 1.0e-14 &&
                    exactParity,
                "Fluvial Priority-Flood spills out of dry pit across saddle without slope inversion (< 1e-14, 1T==4T)");
        }
    }
}

void checkDeepTimeSecularComparison(int& failures) {
    // Full 0 -> 1.57 Gyr -> 4.568 Gyr L4 A/B comparison (surface erosion ON vs OFF) verifying bimodal hypsometry,
    // increased coastline isoperimetric ruggedness, exact conservation, and < 5% wall-clock overhead.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "Secular A/B L4 planet initializes");
    if (!initialized) {
        return;
    }
    auto erodedState = *initialized;
    auto controlState = *initialized;
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs erodedInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const planetEvolution::PlanetStepInputs controlInputs{.workQueue = &workQueue, .enableSurfaceErosion = false};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpointsMillionYears[] = {10.0, 100.0, 500.0, 1000.0, 1570.0, 3000.0, 4568.0};

    double elapsedMillionYears = 0.0;
    double erodedElapsedMilliseconds = 0.0;
    double controlElapsedMilliseconds = 0.0;
    CoastlineMetrics erodedAt1570{};
    CoastlineMetrics controlAt1570{};

    for (const double targetMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStep = elapsedMillionYears < 10.0 ? 1.0 : (elapsedMillionYears < 100.0 ? 10.0 : 100.0);
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStep);
            const time::PhysicalInterval interval{
                .beginSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(elapsedMillionYears * secondsPerMillionYears)},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(stepMillionYears * secondsPerMillionYears)},
            };
            const auto controlStart = std::chrono::steady_clock::now();
            auto controlStep = planetEvolution::advancePlanetColumns(controlState, interval, controlInputs);
            controlElapsedMilliseconds +=
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - controlStart).count();

            const auto erodedStart = std::chrono::steady_clock::now();
            auto erodedStep = planetEvolution::advancePlanetColumns(erodedState, interval, erodedInputs);
            erodedElapsedMilliseconds +=
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - erodedStart).count();

            requireSimulationCondition(failures, controlStep.has_value() && erodedStep.has_value(),
                                       "Secular A/B L4 step succeeds");
            if (!controlStep || !erodedStep) {
                return;
            }
            controlState = std::move(controlStep->columns);
            erodedState = std::move(erodedStep->columns);
            elapsedMillionYears += stepMillionYears;
        }
        if (std::abs(targetMillionYears - 1570.0) < 1.0e-3) {
            erodedAt1570 = computeCoastlineAndHypsometryMetrics(erodedState);
            controlAt1570 = computeCoastlineAndHypsometryMetrics(controlState);
        }
    }

    const auto erodedAt4568 = computeCoastlineAndHypsometryMetrics(erodedState);
    const auto controlAt4568 = computeCoastlineAndHypsometryMetrics(controlState);
    const double wallClockOverheadPercent =
        controlElapsedMilliseconds > 0.0
            ? (100.0 * (erodedElapsedMilliseconds - controlElapsedMilliseconds) / controlElapsedMilliseconds)
            : 0.0;

    if (currentTest.verbose) {
        std::printf("  [Secular 1.57 Gyr L4] dryArea: off=%.1f%% on=%.1f%% | ruggedness: off=%.3f on=%.3f | "
                    "elevOn=[%.0f..%.0f] m\n",
                    100.0 * controlAt1570.dryLandAreaFraction, 100.0 * erodedAt1570.dryLandAreaFraction,
                    controlAt1570.sphericalIsoperimetricRuggedness, erodedAt1570.sphericalIsoperimetricRuggedness,
                    erodedAt1570.minimumElevationMeters, erodedAt1570.maximumElevationMeters);
        std::printf("  [Secular 4.568 Gyr L4] dryArea: off=%.1f%% on=%.1f%% | ruggedness: off=%.3f on=%.3f | "
                    "elevOn=[%.0f..%.0f] m | time off=%.1f s on=%.1f s (overhead=%+.2f%%)\n",
                    100.0 * controlAt4568.dryLandAreaFraction, 100.0 * erodedAt4568.dryLandAreaFraction,
                    controlAt4568.sphericalIsoperimetricRuggedness, erodedAt4568.sphericalIsoperimetricRuggedness,
                    erodedAt4568.minimumElevationMeters, erodedAt4568.maximumElevationMeters,
                    controlElapsedMilliseconds * 1.0e-3, erodedElapsedMilliseconds * 1.0e-3, wallClockOverheadPercent);
    }

    requireSimulationCondition(
        failures,
        erodedAt1570.sphericalIsoperimetricRuggedness > controlAt1570.sphericalIsoperimetricRuggedness &&
            erodedAt4568.sphericalIsoperimetricRuggedness > controlAt4568.sphericalIsoperimetricRuggedness,
        "Deep-time surface erosion increases coastline isoperimetric ruggedness at 1.57 and 4.568 Gyr");
    requireSimulationCondition(
        failures,
        erodedAt4568.dryLandAreaFraction >= 0.85 * controlAt4568.dryLandAreaFraction &&
            erodedAt4568.dryLandAreaFraction <= 0.50 && erodedAt4568.maximumElevationMeters >= 2'500.0,
        "4.568 Gyr secular evolution with erosion preserves bimodal continents and mountain relief");
    requireSimulationCondition(failures, wallClockOverheadPercent < 5.0,
                               "4.568 Gyr full secular wall-clock overhead stays < 5%");
}

} // namespace

int runColumnErosionCoreTests() {
    int failures = 0;
    checkClosedFormErosionLaws(failures);
    checkResolutionInvarianceAndDeltaDeposition(failures);
    checkCoastalSelectivityAndBoundaryWaveParity(failures);
    checkExactConservationAndBitwiseParity(failures);
    checkZeroInvarianceControls(failures);
    checkSedimentProvenanceCoastalPeninsulaAndFluvialSpillover(failures);
    return failures;
}

int runColumnErosionIntegrationTests() {
    int failures = 0;
    checkCoupledCoastlineRuggednessAndOverhead(failures);
    return failures;
}

int runColumnErosionSecularTests() {
    int failures = 0;
    checkDeepTimeSecularComparison(failures);
    return failures;
}

} // namespace derivean::simulation::test
