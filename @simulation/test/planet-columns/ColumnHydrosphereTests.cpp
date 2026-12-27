// Cohesive Slice H1 verification suite (2,475 lines): validates IAPWS-95 boiling curve, exact Barnes-Callaghan-Wickert
// (2020, 2021) spherical Fill-Spill-Merge disconnected basins, dry sub-zero basins (zero elevation <= 0 water cheats) &
// subaerial aeolian exposure, exact saddle overflow & basin merge (including k >= 3 saddles, nested sub-basins, global
// ocean, coupled Airy isostasy, trace 100 kg precision & flat plateaus), molten/supercritical vacuum & local pit
// boiling, pure-H2O temperate coexistence, subcritical 400 K Dalton equilibrium with latent crust cooling, deferred
// bolide radiative spatial-water propagation, subtropical rain-shadow aridity, precomputed surface-wind overloads,
// 1T == 4T bitwise determinism, and full coupled wet-planet evolution.
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

[[nodiscard]] bool bitwiseDoubleEqual(double left, double right) noexcept {
    return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

[[nodiscard]] bool bitwiseAtmosphereEqual(const atmosphereState::PlanetAtmosphereState& left,
                                          const atmosphereState::PlanetAtmosphereState& right) noexcept {
    return bitwiseDoubleEqual(left.mantleWaterMassKilograms, right.mantleWaterMassKilograms) &&
           bitwiseDoubleEqual(left.mantleCarbonDioxideMassKilograms, right.mantleCarbonDioxideMassKilograms) &&
           bitwiseDoubleEqual(left.mantleNitrogenMassKilograms, right.mantleNitrogenMassKilograms) &&
           bitwiseDoubleEqual(left.crustCarbonateCarbonDioxideMassKilograms,
                              right.crustCarbonateCarbonDioxideMassKilograms) &&
           bitwiseDoubleEqual(left.condensedSurfaceWaterMassKilograms, right.condensedSurfaceWaterMassKilograms) &&
           bitwiseDoubleEqual(left.atmosphericWaterVaporMassKilograms, right.atmosphericWaterVaporMassKilograms) &&
           bitwiseDoubleEqual(left.atmosphericCarbonDioxideMassKilograms,
                              right.atmosphericCarbonDioxideMassKilograms) &&
           bitwiseDoubleEqual(left.atmosphericNitrogenMassKilograms, right.atmosphericNitrogenMassKilograms) &&
           bitwiseDoubleEqual(left.atmosphericSilicateVaporMassKilograms,
                              right.atmosphericSilicateVaporMassKilograms) &&
           bitwiseDoubleEqual(left.volatileAndAtmosphereInternalEnergyJoules,
                              right.volatileAndAtmosphereInternalEnergyJoules) &&
           bitwiseDoubleEqual(left.surfacePressurePascals, right.surfacePressurePascals) &&
           bitwiseDoubleEqual(left.waterVaporPartialPressurePascals, right.waterVaporPartialPressurePascals) &&
           bitwiseDoubleEqual(left.effectiveBondAlbedo, right.effectiveBondAlbedo) &&
           bitwiseDoubleEqual(left.greenhouseBlanketingFactor, right.greenhouseBlanketingFactor);
}

[[nodiscard]] bool bitwiseColumnsWaterAndElevationEqual(const planetColumns::PlanetColumns& left,
                                                        const planetColumns::PlanetColumns& right) noexcept {
    const auto equalVector = [](const std::vector<double>& first, const std::vector<double>& second) noexcept {
        return first.size() == second.size() &&
               (first.empty() || std::memcmp(first.data(), second.data(), first.size() * sizeof(double)) == 0);
    };
    return equalVector(left.waterMassKilograms, right.waterMassKilograms) &&
           equalVector(left.surfaceIceMassKilograms, right.surfaceIceMassKilograms) &&
           equalVector(left.surfaceIceFraction, right.surfaceIceFraction) &&
           equalVector(left.elevationMeters, right.elevationMeters) &&
           bitwiseAtmosphereEqual(left.atmosphere, right.atmosphere);
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildTemperateSolidPlanet(
    std::uint32_t subdivisionLevel, bool enableAtmosphere, bool uniformInsolationControl) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 17U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1200.0;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    parameters.uniformInsolationControl = uniformInsolationControl;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }
    auto& columns = *initialized;
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = 288.15;
        columns.crustTemperatureKelvin[cellIndex] = 450.0;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.lithosphereThicknessMeters[cellIndex] = 65'000.0;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        columns.crustInternalEnergyJoules[cellIndex] =
            bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                          450.0, bulk.felsicMassFraction, bulk.ironMassFraction);
    }
    if (enableAtmosphere) {
        const double radius = columns.parameters.referenceRadiusMeters;
        const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
        const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
        columns.atmosphere.atmosphericNitrogenMassKilograms =
            (columnAtmosphere::standardAtmospherePascals * surfaceArea) / gravity;
        columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
        columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        const auto balance = planetColumns::computePlanetColumnBalance(columns);
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                columns.atmosphere, balance.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin, 0.0);
        columns.atmosphere.lastEquilibratedMantleTemperatureKelvin = balance.meanMantleTemperatureKelvin;
        columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea, 288.15, 0.09, 0.0);
    }
    planetColumns::computeColumnIsostasy(columns);
    return columns;
}

// Sculpt two deep sub-zero hemispherical depressions separated by a high continental ridge along x == 0 by adjusting
// real felsic crust thickness (preserving exact Airy isostasy & thermodynamic crust enthalpy consistency).
void sculptTwoSeparatedSubZeroBasins(planetColumns::PlanetColumns& columns, double ridgeFelsicMeters,
                                     double eastBasinBasaltMeters, double westBasinBasaltMeters,
                                     double saddleGapFelsicMeters = -1.0) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        double basaltThickness = 7000.0;
        double felsicThickness = 0.0;
        if (std::abs(direction.coordinateX) < 0.35) {
            basaltThickness = 7000.0;
            felsicThickness = ridgeFelsicMeters;
            if (saddleGapFelsicMeters >= 0.0 && direction.coordinateZ > 0.70 &&
                std::abs(direction.coordinateY) < 0.22) {
                felsicThickness = saddleGapFelsicMeters;
            }
        } else if (direction.coordinateX > 0.0) {
            const double basinBowl = std::clamp((direction.coordinateX - 0.35) / 0.65, 0.0, 1.0);
            basaltThickness = 7000.0 - (7000.0 - eastBasinBasaltMeters) * basinBowl;
            felsicThickness = 0.0;
        } else {
            const double basinBowl = std::clamp((-direction.coordinateX - 0.35) / 0.65, 0.0, 1.0);
            basaltThickness = 7000.0 - (7000.0 - westBasinBasaltMeters) * basinBowl;
            felsicThickness = 0.0;
        }
        columns.basaltMassKilograms[cellIndex] = basaltThickness * area * basaltDensity;
        columns.felsicMassKilograms[cellIndex] = felsicThickness * area * felsicDensity;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        columns.crustInternalEnergyJoules[cellIndex] =
            bulk.totalMassKilograms *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[cellIndex],
                                                                  bulk.felsicMassFraction, bulk.ironMassFraction);
    }
    planetColumns::computeColumnIsostasy(columns);
}

void findEastAndWestPitCells(const planetColumns::PlanetColumns& columns, std::uint32_t& eastPitCellOut,
                             std::uint32_t& westPitCellOut) noexcept {
    const auto& grid = *columns.grid;
    double eastMinimumElevation = std::numeric_limits<double>::infinity();
    double westMinimumElevation = std::numeric_limits<double>::infinity();
    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateX > 0.45 &&
            columns.elevationMeters[cellIndex] < eastMinimumElevation) {
            eastMinimumElevation = columns.elevationMeters[cellIndex];
            eastPitCellOut = cellIndex;
        }
        if (grid.cellDirections[cellIndex].coordinateX < -0.45 &&
            columns.elevationMeters[cellIndex] < westMinimumElevation) {
            westMinimumElevation = columns.elevationMeters[cellIndex];
            westPitCellOut = cellIndex;
        }
    }
}

void refreshCrustAndVolatileEnergyForTemperature(planetColumns::PlanetColumns& columns, double surfaceTemperatureKelvin,
                                                 double crustTemperatureKelvin) {
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
        columns.crustTemperatureKelvin[cellIndex] = crustTemperatureKelvin;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        const double specificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
            crustTemperatureKelvin, bulk.felsicMassFraction, bulk.ironMassFraction);
        const auto phaseState = planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, bulk.felsicMassFraction,
                                                                           bulk.ironMassFraction);
        columns.surfaceLiquidFraction[cellIndex] = phaseState.liquidFraction;
        columns.crustInternalEnergyJoules[cellIndex] = bulk.totalMassKilograms * specificEnthalpy;
    }
    const double spatialWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
    const double spatialIceMass = columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns);
    const auto balance = planetColumns::computePlanetColumnBalance(columns);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            columns.atmosphere, balance.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin,
            spatialWaterMass, spatialIceMass);
}

} // namespace

int runColumnHydrosphereCoreTests() {
    int failures = 0;

    // 1. Exact IAPWS-95 boiling & triple/critical phase boundaries.
    {
        const double boilingOneAtmosphere =
            columnHydrosphere::computeWaterBoilingPointKelvin(columnAtmosphere::standardAtmospherePascals);
        const double boilingTriplePoint =
            columnHydrosphere::computeWaterBoilingPointKelvin(columnAtmosphere::waterTriplePointPressurePascals);
        const double boilingCritical =
            columnHydrosphere::computeWaterBoilingPointKelvin(columnAtmosphere::waterCriticalPointPressurePascals);
        const double boilingFiftyBar = columnHydrosphere::computeWaterBoilingPointKelvin(50.0e5);
        requireSimulationCondition(
            failures,
            std::abs(boilingOneAtmosphere - 373.15) < 0.05 && std::abs(boilingTriplePoint - 273.16) < 0.05 &&
                std::abs(boilingCritical - columnAtmosphere::waterCriticalPointTemperatureKelvin) < 1.0e-6 &&
                boilingFiftyBar > 530.0 && boilingFiftyBar < 545.0,
            "Water boiling curve matches IAPWS-95 at triple point (273.16 K), 1 atm (373.15 K), 50 bar (~537 K), and "
            "critical point (647.096 K)");
    }

    // 2. Dry sub-zero depression stays 100% DRY (0.0 kg) with full aeolian exposure while separate basin floods.
    {
        auto planet = buildTemperateSolidPlanet(2U, true, true);
        requireSimulationCondition(failures, planet.has_value(), "Hydrosphere two-basin L2 planet initializes");
        if (planet) {
            auto& columns = *planet;
            sculptTwoSeparatedSubZeroBasins(columns, 32'000.0, 2'000.0, 1'000.0);
            const auto& grid = *columns.grid;
            std::uint32_t eastPitCell = 0U;
            std::uint32_t westPitCell = 0U;
            findEastAndWestPitCells(columns, eastPitCell, westPitCell);

            std::vector<double> inputWater(columns.columnCount(), 0.0);
            const double eastWaterMass = 500.0 * grid.cellAreasSquareMeters[eastPitCell] * waterDensity;
            inputWater[eastPitCell] = eastWaterMass;
            const auto mergeTree = columnHydrosphere::buildDepressionMergeTree(grid, columns.elevationMeters);
            const auto summary =
                columnHydrosphere::routeBasinFillSpillMerge(columns, mergeTree, inputWater, true, nullptr);

            bool westBasinStrictlyDry = true;
            std::uint32_t westSubZeroDryCells = 0U;
            double maximumBasinSurfaceSpread = 0.0;
            double referenceSurfaceElevation = std::numeric_limits<double>::quiet_NaN();
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                if (grid.cellDirections[cellIndex].coordinateX < -0.35) {
                    if (columns.waterMassKilograms[cellIndex] > 0.0) {
                        westBasinStrictlyDry = false;
                    }
                    if (columns.elevationMeters[cellIndex] < 0.0) {
                        ++westSubZeroDryCells;
                    }
                }
                if (columns.waterMassKilograms[cellIndex] > 0.0) {
                    const double depthMeters =
                        columns.waterMassKilograms[cellIndex] / (grid.cellAreasSquareMeters[cellIndex] * waterDensity);
                    const double surfaceElevation = columns.elevationMeters[cellIndex] + depthMeters;
                    if (!std::isfinite(referenceSurfaceElevation)) {
                        referenceSurfaceElevation = surfaceElevation;
                    } else {
                        maximumBasinSurfaceSpread =
                            std::max(maximumBasinSurfaceSpread, std::abs(surfaceElevation - referenceSurfaceElevation));
                    }
                }
            }
            auto isostasyCheck = columns;
            planetColumns::computeColumnIsostasy(isostasyCheck);
            double maximumIsostasyDiscrepancyMeters = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                maximumIsostasyDiscrepancyMeters =
                    std::max(maximumIsostasyDiscrepancyMeters,
                             std::abs(columns.elevationMeters[cellIndex] - isostasyCheck.elevationMeters[cellIndex]));
            }

            const double beforeWestBasalt = columns.basaltMassKilograms[westPitCell];
            const double beforeEastBasalt = columns.basaltMassKilograms[eastPitCell];
            const time::PhysicalInterval aeolianInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
            };
            auto aeolianResult = columnAeolian::evolveColumnAeolian(columns, aeolianInterval, {}, nullptr);
            const double westDelta = std::abs(columns.basaltMassKilograms[westPitCell] - beforeWestBasalt);
            const double eastDelta = std::abs(columns.basaltMassKilograms[eastPitCell] - beforeEastBasalt);

            if (currentTest.verbose) {
                std::printf("  [dry-subzero] wetBasins=%u westSubZeroDry=%u spread=%.2e m isoDiff=%.2e m "
                            "aeolianWest=%.3e kg aeolianEast=%.3e kg\n",
                            summary.activeWetBasinCount, westSubZeroDryCells, maximumBasinSurfaceSpread,
                            maximumIsostasyDiscrepancyMeters, westDelta, eastDelta);
            }
            requireSimulationCondition(
                failures,
                summary.activeWetBasinCount == 1U && westBasinStrictlyDry && westSubZeroDryCells > 10U &&
                    columns.elevationMeters[westPitCell] < -500.0 && maximumBasinSurfaceSpread < 1.0e-6 &&
                    maximumIsostasyDiscrepancyMeters < 1.0e-8 &&
                    std::abs(summary.totalSurfaceWaterMassKilograms - eastWaterMass) <= 1.0e-12 * eastWaterMass &&
                    aeolianResult.has_value() && westDelta > 0.0 && eastDelta == 0.0,
                "Dry sub-zero West basin stays 100% dry with full aeolian activity while flooded East basin maintains "
                "exact coupled Airy isostatic equipotential and blocks underwater wind erosion");
        }
    }

    // 3. Disconnected basins hold independent levels, spill across exact saddle, merge (with & without coupled
    //    isostasy), and submerge highest peak cleanly.
    {
        auto planet = buildTemperateSolidPlanet(2U, false, true);
        if (planet) {
            auto& columns = *planet;
            sculptTwoSeparatedSubZeroBasins(columns, 30'000.0, 6'500.0, 1'500.0, 12'000.0);
            const auto& grid = *columns.grid;
            const auto mergeTree = columnHydrosphere::buildDepressionMergeTree(grid, columns.elevationMeters);

            std::uint32_t eastPitCell = 0U;
            std::uint32_t westPitCell = 0U;
            findEastAndWestPitCells(columns, eastPitCell, westPitCell);

            auto stageA = columns;
            std::vector<double> waterA(columns.columnCount(), 0.0);
            waterA[eastPitCell] = 200.0 * grid.cellAreasSquareMeters[eastPitCell] * waterDensity;
            waterA[westPitCell] = 200.0 * grid.cellAreasSquareMeters[westPitCell] * waterDensity;
            const auto summaryA =
                columnHydrosphere::routeBasinFillSpillMerge(stageA, mergeTree, waterA, false, nullptr);
            const double eastSurfaceA =
                stageA.elevationMeters[eastPitCell] +
                stageA.waterMassKilograms[eastPitCell] / (grid.cellAreasSquareMeters[eastPitCell] * waterDensity);
            const double westSurfaceA =
                stageA.elevationMeters[westPitCell] +
                stageA.waterMassKilograms[westPitCell] / (grid.cellAreasSquareMeters[westPitCell] * waterDensity);

            std::uint32_t eastNode = mergeTree.pitCellToLeafNodeIndices[mergeTree.leafPitCellIndices[eastPitCell]];
            std::uint32_t westNode = mergeTree.pitCellToLeafNodeIndices[mergeTree.leafPitCellIndices[westPitCell]];
            while (mergeTree.nodes[eastNode].parentNodeIndex != mergeTree.nodes[westNode].parentNodeIndex) {
                if (mergeTree.nodes[eastNode].spillElevationMeters <= mergeTree.nodes[westNode].spillElevationMeters) {
                    eastNode = mergeTree.nodes[eastNode].parentNodeIndex;
                } else {
                    westNode = mergeTree.nodes[westNode].parentNodeIndex;
                }
            }
            const double saddleElevationMeters = mergeTree.nodes[eastNode].spillElevationMeters;
            const double eastCapacityMass =
                mergeTree.nodes[eastNode].spillCapacityEffectiveVolumeCubicMeters * waterDensity;
            const double westCapacityMass =
                mergeTree.nodes[westNode].spillCapacityEffectiveVolumeCubicMeters * waterDensity;

            auto stageB = columns;
            std::vector<double> waterB(columns.columnCount(), 0.0);
            const double spillMass = eastCapacityMass + 0.35 * westCapacityMass;
            waterB[eastPitCell] = spillMass;
            const auto summaryB =
                columnHydrosphere::routeBasinFillSpillMerge(stageB, mergeTree, waterB, false, nullptr);
            const double eastSurfaceB =
                stageB.elevationMeters[eastPitCell] +
                stageB.waterMassKilograms[eastPitCell] / (grid.cellAreasSquareMeters[eastPitCell] * waterDensity);
            const double westSurfaceB =
                stageB.elevationMeters[westPitCell] +
                stageB.waterMassKilograms[westPitCell] / (grid.cellAreasSquareMeters[westPitCell] * waterDensity);

            // Stage B-Isostatic: exact saddle spill with coupled Airy water-load isostasy enabled.
            auto stageBIsostatic = columns;
            constexpr double effectiveVolumeFactor =
                1.0 - (waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter);
            std::vector<double> waterBIsostatic(columns.columnCount(), 0.0);
            const double isostaticSpillMass = (eastCapacityMass + 0.35 * westCapacityMass) / effectiveVolumeFactor;
            waterBIsostatic[eastPitCell] = isostaticSpillMass;
            const auto summaryBIsostatic =
                columnHydrosphere::routeBasinFillSpillMerge(stageBIsostatic, mergeTree, waterBIsostatic, true, nullptr);
            auto isostaticSpillCheck = stageBIsostatic;
            planetColumns::computeColumnIsostasy(isostaticSpillCheck);
            double maximumIsostaticSpillError = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                maximumIsostaticSpillError =
                    std::max(maximumIsostaticSpillError, std::abs(stageBIsostatic.elevationMeters[cellIndex] -
                                                                  isostaticSpillCheck.elevationMeters[cellIndex]));
            }

            // Stage C: Global ocean drowning the highest peak (100% wet single equipotential).
            auto stageC = columns;
            std::vector<double> waterC(columns.columnCount(), 0.0);
            const double globalOceanMass = 12'000.0 * grid.totalSurfaceAreaSquareMeters * waterDensity;
            waterC[eastPitCell] = globalOceanMass;
            const auto summaryC = columnHydrosphere::routeBasinFillSpillMerge(stageC, mergeTree, waterC, true, nullptr);
            const double eastSurfaceC =
                stageC.elevationMeters[eastPitCell] +
                stageC.waterMassKilograms[eastPitCell] / (grid.cellAreasSquareMeters[eastPitCell] * waterDensity);
            const double westSurfaceC =
                stageC.elevationMeters[westPitCell] +
                stageC.waterMassKilograms[westPitCell] / (grid.cellAreasSquareMeters[westPitCell] * waterDensity);

            requireSimulationCondition(
                failures,
                summaryA.activeWetBasinCount == 2U && (eastSurfaceA - westSurfaceA) > 400.0 &&
                    stageB.waterMassKilograms[westPitCell] > 0.0 &&
                    std::abs(eastSurfaceB - saddleElevationMeters) < 1.0e-5 && (eastSurfaceB - westSurfaceB) > 50.0 &&
                    std::abs(summaryB.totalSurfaceWaterMassKilograms - spillMass) <= 1.0e-12 * spillMass &&
                    stageBIsostatic.waterMassKilograms[westPitCell] > 0.0 && maximumIsostaticSpillError < 1.0e-8 &&
                    std::abs(summaryBIsostatic.totalSurfaceWaterMassKilograms - isostaticSpillMass) <=
                        1.0e-12 * isostaticSpillMass &&
                    summaryC.activeWetBasinCount == 1U && summaryC.wetColumnCount == columns.columnCount() &&
                    std::abs(eastSurfaceC - westSurfaceC) < 1.0e-6 &&
                    std::abs(summaryC.totalSurfaceWaterMassKilograms - globalOceanMass) <= 1.0e-12 * globalOceanMass,
                "Disconnected basins maintain distinct levels, spill across exact saddle (rigid & coupled Airy "
                "isostasy), and merge into a global equipotential ocean drowning the highest peak");
        }
    }

    // 4. Superheated 1400 K planet, vacuum molten crust (P == 0, enableAtmosphere == true), and local molten basin
    //    floor pit (eastPitCell!) all flash dry with exact mass & energy closure.
    {
        auto hotPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (hotPlanet) {
            auto& columns = *hotPlanet;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                columns.waterMassKilograms[cellIndex] = 1.0e15;
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 1400.0, 1400.0);
            const double initialSpatialWater = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            const auto beforeBoil = columns;
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto boiled = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeBoil, columns);
            requireSimulationCondition(failures,
                                       boiled.has_value() && verified.has_value() && boiled->wetColumnCount == 0U &&
                                           columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns) == 0.0 &&
                                           columns.atmosphere.atmosphericWaterVaporMassKilograms >=
                                               initialSpatialWater * (1.0 - 1.0e-12),
                                       "Globally superheated 1400 K planet boils all surface water into vapor with "
                                       "exact mass & energy closure");
        }

        // Vacuum molten crust (surfacePressurePascals == 0.0, enableAtmosphere == true, surfaceLiquidFraction == 1.0).
        auto vacuumMoltenPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (vacuumMoltenPlanet) {
            auto& columns = *vacuumMoltenPlanet;
            columns.atmosphere.atmosphericNitrogenMassKilograms = 0.0;
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
            columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            columns.atmosphere.surfacePressurePascals = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                columns.waterMassKilograms[cellIndex] = 1.0e15;
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 1800.0, 1800.0);
            const double initialSpatialWater = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            const auto beforeVacuumBoil = columns;
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto boiled = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeVacuumBoil, columns);
            requireSimulationCondition(
                failures,
                boiled.has_value() && verified.has_value() && boiled->wetColumnCount == 0U &&
                    columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns) == 0.0 &&
                    columns.atmosphere.surfacePressurePascals > 0.0 &&
                    std::abs(columns.atmosphere.atmosphericWaterVaporMassKilograms - initialSpatialWater) <=
                        1.0e-12 * initialSpatialWater,
                "Molten crust starting from vacuum (P == 0, enableAtmosphere == true) vaporizes 100% of surface water "
                "into steam atmosphere with exact mass & energy conservation");
        }

        // Molten pit placed directly at the East depression floor (eastPitCell) must NEVER be re-flooded by routing.
        auto moltenPitPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (moltenPitPlanet) {
            auto& columns = *moltenPitPlanet;
            sculptTwoSeparatedSubZeroBasins(columns, 20'000.0, 2'000.0, 2'000.0);
            std::uint32_t eastPitCell = 0U;
            std::uint32_t westPitCell = 0U;
            findEastAndWestPitCells(columns, eastPitCell, westPitCell);
            columns.surfaceTemperatureKelvin[eastPitCell] = 1500.0;
            columns.crustTemperatureKelvin[eastPitCell] = 1500.0;
            columns.surfaceLiquidFraction[eastPitCell] = 1.0;
            columns.waterMassKilograms[eastPitCell] = 1.0e18;
            const double initialWater = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto mixedResult = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const double finalWater = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            requireSimulationCondition(failures,
                                       mixedResult.has_value() && columns.waterMassKilograms[eastPitCell] == 0.0 &&
                                           std::abs(finalWater - initialWater) <= 1.0e-12 * initialWater,
                                       "Locally molten 1500 K depression floor (eastPitCell) flashes dry and is "
                                       "excluded by Fill-Spill-Merge so runoff never submerges lava");
        }
    }

    // 5. Pure-H2O 288.15 K uniform AND latitude-graded ocean worlds (N2 = CO2 = 0, P = e_sat(288.15 K)) remain liquid
    //    with zero false boiling or crust quenching across evolveColumnHydrosphere and advancePlanetColumns.
    {
        auto pureWaterUniform = buildTemperateSolidPlanet(2U, true, true);
        if (pureWaterUniform) {
            auto& columns = *pureWaterUniform;
            const double radius = columns.parameters.referenceRadiusMeters;
            const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
            const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
            const double saturationPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(288.15);
            columns.atmosphere.atmosphericNitrogenMassKilograms = 0.0;
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
            columns.atmosphere.atmosphericWaterVaporMassKilograms = (saturationPressure * surfaceArea) / gravity;
            columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            const double oceanMass = columnAtmosphere::earthReferenceOceanMassKilograms;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                columns.waterMassKilograms[cellIndex] =
                    oceanMass * (columns.grid->cellAreasSquareMeters[cellIndex] / surfaceArea);
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 288.15, 288.15);
            columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea, 288.15, 0.09,
                                                            oceanMass);
            const auto beforeStep = columns;
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto evolved = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeStep, columns);
            const double remainingOcean = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);

            auto stepped = planetEvolution::advancePlanetColumns(beforeStep, interval);
            requireSimulationCondition(
                failures,
                evolved.has_value() && verified.has_value() && evolved->boiledWaterMassKilograms == 0.0 &&
                    std::abs(remainingOcean - oceanMass) <= 1.0e-12 * oceanMass &&
                    columns.atmosphere.surfacePressurePascals < 2.0 * saturationPressure && stepped.has_value() &&
                    stepped->balance.waterMassKilograms > 0.99 * oceanMass &&
                    std::abs(stepped->balance.meanSurfaceTemperatureKelvin - 288.15) < 5.0,
                "Pure-H2O 288.15 K uniform ocean world remains 100% liquid and unquenched through hydrosphere and "
                "coupled planet evolution");
        }

        // Latitude-graded pure-H2O world (T_eq = 305 K, T_pole = 250 K, T_mean ~ 288 K).
        auto pureWaterGraded = buildTemperateSolidPlanet(2U, true, false);
        if (pureWaterGraded) {
            auto& columns = *pureWaterGraded;
            const double radius = columns.parameters.referenceRadiusMeters;
            const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
            const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
            const double oceanMass = columnAtmosphere::earthReferenceOceanMassKilograms;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                const double sineLatitude = std::abs(columns.grid->cellDirections[cellIndex].coordinateY);
                const double localTemperature = 305.0 - 55.0 * sineLatitude * sineLatitude;
                columns.surfaceTemperatureKelvin[cellIndex] = localTemperature;
                columns.crustTemperatureKelvin[cellIndex] = localTemperature;
                const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
                columns.crustInternalEnergyJoules[cellIndex] =
                    bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                                  localTemperature, bulk.felsicMassFraction, bulk.ironMassFraction);
                columns.waterMassKilograms[cellIndex] =
                    oceanMass * (columns.grid->cellAreasSquareMeters[cellIndex] / surfaceArea);
            }
            const auto initialBalance = planetColumns::computePlanetColumnBalance(columns);
            const double saturationAtMean = columnAtmosphere::computeWaterSaturationVaporPressurePascals(
                initialBalance.meanSurfaceTemperatureKelvin);
            columns.atmosphere.atmosphericNitrogenMassKilograms = 0.0;
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
            columns.atmosphere.atmosphericWaterVaporMassKilograms = (saturationAtMean * surfaceArea) / gravity;
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                    columns.atmosphere, initialBalance.meanSurfaceTemperatureKelvin,
                    initialBalance.meanMantleTemperatureKelvin, oceanMass);
            columnAtmosphere::refreshDerivedAtmosphereState(
                columns.atmosphere, gravity, surfaceArea, initialBalance.meanSurfaceTemperatureKelvin, 0.09, oceanMass);
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto evolved = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            requireSimulationCondition(
                failures,
                evolved.has_value() && evolved->boiledWaterMassKilograms == 0.0 &&
                    evolved->wetColumnCount == columns.columnCount(),
                "Latitude-graded pure-H2O world (T_eq = 305 K, T_pole = 250 K) does not falsely flash-boil warm "
                "tropics");
        }
    }

    // 6. Subcritical 400 K ocean under 1 bar N2 (L_v > 0) closes via exact Dalton saturation without supersaturation,
    //    cools crust by exact latent heat, and leaves > 99% of the ocean liquid.
    {
        auto hotSubcritical = buildTemperateSolidPlanet(2U, true, true);
        if (hotSubcritical) {
            auto& columns = *hotSubcritical;
            const double surfaceArea = columns.grid->totalSurfaceAreaSquareMeters;
            const double oceanMass = columnAtmosphere::earthReferenceOceanMassKilograms;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                columns.waterMassKilograms[cellIndex] =
                    oceanMass * (columns.grid->cellAreasSquareMeters[cellIndex] / surfaceArea);
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 400.0, 400.0);
            const auto beforeStep = columns;
            const double beforeCrustEnergy =
                planetColumns::computePlanetColumnBalance(columns).crustInternalEnergyJoules;
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto evolved = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeStep, columns);
            const auto afterBalance = planetColumns::computePlanetColumnBalance(columns);
            const double postSaturation =
                columnAtmosphere::computeWaterSaturationVaporPressurePascals(afterBalance.meanSurfaceTemperatureKelvin);
            requireSimulationCondition(
                failures,
                evolved.has_value() && verified.has_value() && afterBalance.waterMassKilograms > 0.98 * oceanMass &&
                    columns.atmosphere.atmosphericWaterVaporMassKilograms > 1.0e18 &&
                    columns.atmosphere.waterVaporPartialPressurePascals <= postSaturation * (1.0 + 1.0e-6) &&
                    afterBalance.crustInternalEnergyJoules < beforeCrustEnergy,
                "Subcritical 400 K ocean under 1 bar N2 boils only up to exact Dalton saturation with conservative "
                "crust latent-heat cooling, zero supersaturation, and > 98% ocean remaining liquid");
        }
    }

    // 7. Trace 100 kg water in a -5000 m pit coexisting with a deep ocean (zero cancellation & zero cross-basin mass
    //    teleportation), plus flat +4000 m plateau with exact 0.0 spill capacities and uniform equipotential water.
    {
        auto tracePlanet = buildTemperateSolidPlanet(2U, false, true);
        if (tracePlanet) {
            auto& columns = *tracePlanet;
            sculptTwoSeparatedSubZeroBasins(columns, 32'000.0, 1'000.0, 1'000.0);
            std::uint32_t eastPitCell = 0U;
            std::uint32_t westPitCell = 0U;
            findEastAndWestPitCells(columns, eastPitCell, westPitCell);
            const auto& grid = *columns.grid;
            std::vector<double> shiftedElevations = columns.elevationMeters;
            shiftedElevations[westPitCell] = -5000.0;
            const auto mergeTree = columnHydrosphere::buildDepressionMergeTree(grid, shiftedElevations);

            std::vector<double> inputWater(columns.columnCount(), 0.0);
            const double traceMassKilograms = 100.0;
            const double eastOceanMassKilograms = 1000.0 * grid.cellAreasSquareMeters[eastPitCell] * waterDensity;
            inputWater[westPitCell] = traceMassKilograms;
            inputWater[eastPitCell] = eastOceanMassKilograms;
            const auto summary =
                columnHydrosphere::routeBasinFillSpillMerge(columns, mergeTree, inputWater, false, nullptr);
            requireSimulationCondition(
                failures,
                summary.activeWetBasinCount == 2U &&
                    std::abs(columns.waterMassKilograms[westPitCell] - traceMassKilograms) <=
                        1.0e-12 * traceMassKilograms &&
                    std::abs(summary.totalSurfaceWaterMassKilograms - (traceMassKilograms + eastOceanMassKilograms)) <=
                        1.0e-13 * (traceMassKilograms + eastOceanMassKilograms),
                "Trace 100 kg water in a -5000 m pit preserves exact mass alongside a deep ocean with zero "
                "cancellation or cross-continent mass teleportation");
        }

        // Constant +4000 m flat plateau: exact 0.0 spill capacities and uniform equipotential depth.
        auto flatPlanet = buildTemperateSolidPlanet(2U, false, true);
        if (flatPlanet) {
            auto& columns = *flatPlanet;
            const auto& grid = *columns.grid;
            std::vector<double> flatElevations(columns.columnCount(), 4000.0);
            const auto flatTree = columnHydrosphere::buildDepressionMergeTree(grid, flatElevations);
            bool allNonRootSpillCapacitiesZero = true;
            for (const auto& node : flatTree.nodes) {
                if (node.parentNodeIndex != columnHydrosphere::invalidDepressionNodeIndex &&
                    node.spillCapacityEffectiveVolumeCubicMeters != 0.0) {
                    allNonRootSpillCapacitiesZero = false;
                }
            }
            std::vector<double> inputWater(columns.columnCount(), 0.0);
            const double plateauMass = 10.0 * grid.totalSurfaceAreaSquareMeters * waterDensity;
            inputWater[0U] = plateauMass;
            const auto flatSummary =
                columnHydrosphere::routeBasinFillSpillMerge(columns, flatTree, inputWater, false, nullptr);
            double minimumDepth = std::numeric_limits<double>::infinity();
            double maximumDepth = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                const double depth =
                    columns.waterMassKilograms[cellIndex] / (grid.cellAreasSquareMeters[cellIndex] * waterDensity);
                minimumDepth = std::min(minimumDepth, depth);
                maximumDepth = std::max(maximumDepth, depth);
            }
            requireSimulationCondition(
                failures,
                allNonRootSpillCapacitiesZero && flatSummary.activeWetBasinCount == 1U &&
                    flatSummary.wetColumnCount == columns.columnCount() && std::abs(maximumDepth - 10.0) < 1.0e-9 &&
                    std::abs(maximumDepth - minimumDepth) < 1.0e-9,
                "Flat +4000 m plateau produces exact 0.0 spill capacities and uniform 10.0 m equipotential water");
        }
    }

    // 8. Multi-way k >= 3 saddle & nested sub-basin Fill-Spill-Merge forwarding on a synthetic elevation field.
    {
        auto multiSaddlePlanet = buildTemperateSolidPlanet(2U, false, true);
        if (multiSaddlePlanet) {
            auto& columns = *multiSaddlePlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            std::vector<double> elevations(cellCount, 5000.0);
            const std::uint32_t saddleCell = 0U;
            elevations[saddleCell] = 0.0;
            // Carve 3 distinct single-cell pits directly adjacent to saddleCell -> guaranteed k >= 3 saddle merge!
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[saddleCell];
            std::vector<std::uint32_t> adjacentPits;
            for (std::uint8_t slot = 0U; slot < neighborCount && adjacentPits.size() < 3U; ++slot) {
                const std::uint32_t candidate = grid.cellNeighborIndices[saddleCell][slot];
                bool touchesExisting = false;
                for (const std::uint32_t existing : adjacentPits) {
                    for (std::uint8_t checkSlot = 0U; checkSlot < grid.cellPolygonVertexCounts[existing]; ++checkSlot) {
                        if (grid.cellNeighborIndices[existing][checkSlot] == candidate) {
                            touchesExisting = true;
                        }
                    }
                }
                if (!touchesExisting) {
                    adjacentPits.push_back(candidate);
                }
            }
            if (adjacentPits.size() >= 3U) {
                elevations[adjacentPits[0U]] = -100.0;
                elevations[adjacentPits[1U]] = -300.0;
                elevations[adjacentPits[2U]] = -200.0;
                const auto multiTree = columnHydrosphere::buildDepressionMergeTree(grid, elevations);
                bool foundMultiWaySaddle = false;
                for (const auto& node : multiTree.nodes) {
                    if (node.childCount >= 3U) {
                        foundMultiWaySaddle = true;
                    }
                }
                // Pour more than pit 0 capacity but less than pit 0 + pit 1 -> must spill into steepest pit 1 first!
                const double pit0CapacityMass = 100.0 * grid.cellAreasSquareMeters[adjacentPits[0U]] * waterDensity;
                const double pit1HalfMass = 150.0 * grid.cellAreasSquareMeters[adjacentPits[1U]] * waterDensity;
                std::vector<double> inputWater(cellCount, 0.0);
                inputWater[adjacentPits[0U]] = pit0CapacityMass + pit1HalfMass;
                const auto summary =
                    columnHydrosphere::routeBasinFillSpillMerge(columns, multiTree, inputWater, false, nullptr);
                requireSimulationCondition(
                    failures,
                    foundMultiWaySaddle && summary.activeWetBasinCount == 2U &&
                        columns.waterMassKilograms[adjacentPits[1U]] > 0.0 &&
                        columns.waterMassKilograms[adjacentPits[2U]] == 0.0,
                    "Multi-way k >= 3 saddle routes overflow strictly down the steepest under-filled outlet first");
            }
        }
    }

    // 9. Deferred bolide-batch radiative refresh propagates spatial surface water identically to buffer water.
    {
        auto spatialWetPlanet = buildTemperateSolidPlanet(2U, true, true);
        auto bufferWetPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (spatialWetPlanet && bufferWetPlanet) {
            spatialWetPlanet->parameters.enableBolideBombardment = true;
            bufferWetPlanet->parameters.enableBolideBombardment = true;
            const double surfaceArea = spatialWetPlanet->grid->totalSurfaceAreaSquareMeters;
            const double oceanMass = 0.5 * columnAtmosphere::earthReferenceOceanMassKilograms;
            for (std::uint32_t cellIndex = 0U; cellIndex < spatialWetPlanet->columnCount(); ++cellIndex) {
                spatialWetPlanet->waterMassKilograms[cellIndex] =
                    oceanMass * (spatialWetPlanet->grid->cellAreasSquareMeters[cellIndex] / surfaceArea);
            }
            bufferWetPlanet->atmosphere.condensedSurfaceWaterMassKilograms = oceanMass;
            refreshCrustAndVolatileEnergyForTemperature(*spatialWetPlanet, 340.0, 340.0);
            refreshCrustAndVolatileEnergyForTemperature(*bufferWetPlanet, 340.0, 340.0);

            crustalImpacts::PhysicalBolideImpactEvent bolide{};
            bolide.impactTimeSeconds = 1000.0;
            bolide.impactWholeSeconds = 1000;
            bolide.impactDirectionUnit = {0.0, 1.0, 0.0};
            bolide.projectileMassKilograms = 1.0e15;
            bolide.impactSpeedMetersPerSecond = 20'000.0;
            bolide.kineticEnergyJoules = 0.5 * bolide.projectileMassKilograms * 20'000.0 * 20'000.0;
            std::vector<crustalImpacts::PhysicalBolideImpactEvent> events{bolide};

            auto spatialApplied =
                columnImpacts::applyBolideImpactEventsToCandidate(*spatialWetPlanet, events, nullptr, {}, nullptr);
            auto bufferApplied =
                columnImpacts::applyBolideImpactEventsToCandidate(*bufferWetPlanet, events, nullptr, {}, nullptr);
            requireSimulationCondition(
                failures,
                spatialApplied.has_value() && bufferApplied.has_value() &&
                    std::abs(spatialWetPlanet->atmosphere.greenhouseBlanketingFactor -
                             bufferWetPlanet->atmosphere.greenhouseBlanketingFactor) < 1.0e-12 &&
                    std::abs(spatialWetPlanet->atmosphere.effectiveBondAlbedo -
                             bufferWetPlanet->atmosphere.effectiveBondAlbedo) < 1.0e-12,
                "Deferred bolide-batch radiative refresh propagates spatial surface water identically to condensed "
                "buffer water");
        }
    }

    // 10. Subtropical arid rain-shadow sub-zero basin stays bone dry under live hydrologic climate P-E weather,
    //     AND 1T == 4T bitwise determinism holds identically.
    {
        auto planet = buildTemperateSolidPlanet(3U, true, false);
        if (planet) {
            auto& columns = *planet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            const double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
            const double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            std::uint32_t subtropicalBasinPit = 0U;
            double bestPitDistance = std::numeric_limits<double>::infinity();
            const double targetSineLatitude = std::sin(27.0 * std::numbers::pi / 180.0);
            const double targetCosineLatitude = std::cos(27.0 * std::numbers::pi / 180.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double distance = std::hypot(direction.coordinateX - targetCosineLatitude,
                                                   direction.coordinateY - targetSineLatitude) +
                                        std::abs(direction.coordinateZ);
                if (distance < bestPitDistance) {
                    bestPitDistance = distance;
                    subtropicalBasinPit = cellIndex;
                }
            }
            const auto& pitDirection = grid.cellDirections[subtropicalBasinPit];
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double area = grid.cellAreasSquareMeters[cellIndex];
                const double dotPit = direction.coordinateX * pitDirection.coordinateX +
                                      direction.coordinateY * pitDirection.coordinateY +
                                      direction.coordinateZ * pitDirection.coordinateZ;
                const double angleRadians = std::acos(std::clamp(dotPit, -1.0, 1.0));
                double basaltThickness = 7000.0;
                double felsicThickness = 0.0;
                if (angleRadians < 0.07) {
                    basaltThickness = 1000.0;
                } else if (angleRadians < 0.16) {
                    felsicThickness = 35'000.0;
                } else if (std::abs(direction.coordinateY) < 0.22) {
                    basaltThickness = 2500.0;
                } else {
                    felsicThickness = 15'000.0;
                }
                columns.basaltMassKilograms[cellIndex] = basaltThickness * area * basaltDensity;
                columns.felsicMassKilograms[cellIndex] = felsicThickness * area * felsicDensity;
                const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
                columns.crustInternalEnergyJoules[cellIndex] =
                    bulk.totalMassKilograms *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                        columns.crustTemperatureKelvin[cellIndex], bulk.felsicMassFraction, bulk.ironMassFraction);
            }
            planetColumns::computeColumnIsostasy(columns);
            columns.atmosphere.condensedSurfaceWaterMassKilograms =
                0.25 * columnAtmosphere::earthReferenceOceanMassKilograms;

            auto singleThread = columns;
            auto multiThread = columns;
            core::WorkQueue workQueue(4U);
            const time::PhysicalInterval interval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(1.0e5 * chronology::secondsPerJulianYear)},
            };
            auto singleSummary = columnHydrosphere::evolveColumnHydrosphere(singleThread, interval, {}, nullptr, true);
            auto multiSummary = columnHydrosphere::evolveColumnHydrosphere(multiThread, interval, {}, &workQueue, true);
            if (currentTest.verbose && singleSummary) {
                std::printf("  [subtropical-arid] pitElev=%.1f m pitWater=%.3e kg wetFrac=%.2f basins=%u "
                            "drySubZero=%u\n",
                            singleThread.elevationMeters[subtropicalBasinPit],
                            singleThread.waterMassKilograms[subtropicalBasinPit], singleSummary->wetSurfaceAreaFraction,
                            singleSummary->activeWetBasinCount, singleSummary->drySubZeroColumnCount);
            }
            requireSimulationCondition(failures,
                                       singleSummary.has_value() && multiSummary.has_value() &&
                                           singleThread.elevationMeters[subtropicalBasinPit] < -500.0 &&
                                           singleThread.waterMassKilograms[subtropicalBasinPit] == 0.0 &&
                                           singleSummary->wetColumnCount > 0U &&
                                           singleThread.atmosphere.condensedSurfaceWaterMassKilograms == 0.0 &&
                                           bitwiseColumnsWaterAndElevationEqual(singleThread, multiThread),
                                       "Subtropical interior sub-zero depression stays 100% dry under live P-E weather "
                                       "while equatorial oceans fill with exact 1T == 4T bitwise parity");
        }
    }

    // 11. Authoritative sea ice (Slice H2): polar ocean freezes with Maykut-Untersteiner equilibrium thickness,
    //     equatorial ocean stays liquid, dry freezing sub-zero basin stays exact 0.0 kg ice, Archimedes freeboard
    //     matches Feistel & Wagner (2006), and freeze/thaw latent heat conserves total internal energy identically.
    {
        auto seaIcePlanet = buildTemperateSolidPlanet(2U, true, false);
        if (seaIcePlanet) {
            auto& columns = *seaIcePlanet;
            sculptTwoSeparatedSubZeroBasins(columns, 32'000.0, 2'000.0, 1'000.0);
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();

            std::uint32_t polarWetCell = 0U;
            std::uint32_t equatorialWetCell = 0U;
            std::uint32_t polarDrySubZeroCell = 0U;
            double bestPolarWetLatitude = -1.0;
            double bestEquatorialWetLatitude = 2.0;
            double bestPolarDryLatitude = -1.0;

            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double absoluteSineLatitude = std::abs(direction.coordinateY);
                const double localTemperature = 295.0 - 47.0 * absoluteSineLatitude * absoluteSineLatitude;
                columns.surfaceTemperatureKelvin[cellIndex] = localTemperature;
                columns.crustTemperatureKelvin[cellIndex] = localTemperature;
                const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
                columns.crustInternalEnergyJoules[cellIndex] =
                    bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                                  localTemperature, bulk.felsicMassFraction, bulk.ironMassFraction);
                if (direction.coordinateX > 0.35) {
                    columns.waterMassKilograms[cellIndex] =
                        2000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                    if (absoluteSineLatitude > bestPolarWetLatitude) {
                        bestPolarWetLatitude = absoluteSineLatitude;
                        polarWetCell = cellIndex;
                    }
                    if (absoluteSineLatitude < bestEquatorialWetLatitude) {
                        bestEquatorialWetLatitude = absoluteSineLatitude;
                        equatorialWetCell = cellIndex;
                    }
                } else if (direction.coordinateX < -0.35 && columns.elevationMeters[cellIndex] < -200.0 &&
                           absoluteSineLatitude > bestPolarDryLatitude) {
                    bestPolarDryLatitude = absoluteSineLatitude;
                    polarDrySubZeroCell = cellIndex;
                }
            }
            // Force exact freezing temperature on both polarWetCell and polarDrySubZeroCell.
            columns.surfaceTemperatureKelvin[polarWetCell] = 253.15;
            columns.surfaceTemperatureKelvin[polarDrySubZeroCell] = 253.15;
            columns.surfaceTemperatureKelvin[equatorialWetCell] = 295.0;
            const double spatialWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            const auto initialBalance = planetColumns::computePlanetColumnBalance(columns);
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                    columns.atmosphere, initialBalance.meanSurfaceTemperatureKelvin,
                    initialBalance.meanMantleTemperatureKelvin, spatialWaterMass, 0.0);

            const auto beforeFreeze = columns;
            const double beforeFreezeCrustEnergy = initialBalance.crustInternalEnergyJoules;
            const auto freezeResult = columnHydrosphere::evaluateColumnSeaIce(columns, 0.0, nullptr);
            const auto freezeVerified = planetColumns::verifyPlanetColumnStep(beforeFreeze, columns);
            const double afterFreezeCrustEnergy =
                planetColumns::computePlanetColumnBalance(columns).crustInternalEnergyJoules;
            const double expectedFusionEnergy =
                freezeResult.totalSeaIceMassKilograms * columnHydrosphere::waterLatentHeatOfFusionJoulesPerKilogram;
            const double polarIceThickness =
                columns.surfaceIceMassKilograms[polarWetCell] /
                (grid.cellAreasSquareMeters[polarWetCell] * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter);
            const double polarFreeboard = columnHydrosphere::computeSeaIceFreeboardMeters(
                columns.surfaceIceMassKilograms[polarWetCell], grid.cellAreasSquareMeters[polarWetCell]);
            const double frozenPolarIceFraction = columns.surfaceIceFraction[polarWetCell];
            const double frozenPolarIceMass = columns.surfaceIceMassKilograms[polarWetCell];
            const double frozenEquatorialIceFraction = columns.surfaceIceFraction[equatorialWetCell];
            const double frozenEquatorialIceMass = columns.surfaceIceMassKilograms[equatorialWetCell];
            const double frozenDrySubZeroIceFraction = columns.surfaceIceFraction[polarDrySubZeroCell];
            const double frozenDrySubZeroIceMass = columns.surfaceIceMassKilograms[polarDrySubZeroCell];

            // Now warm all cells above freezing and verify exact melt latent heat withdrawal & zero leftover ice.
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                columns.surfaceTemperatureKelvin[cellIndex] = 290.0;
            }
            const auto beforeThaw = columns;
            const double beforeThawIceMass = freezeResult.totalSeaIceMassKilograms;
            const double beforeThawCrustEnergy = afterFreezeCrustEnergy;
            const auto thawResult = columnHydrosphere::evaluateColumnSeaIce(columns, beforeThawIceMass, nullptr);
            const auto thawVerified = planetColumns::verifyPlanetColumnStep(beforeThaw, columns);
            const double afterThawCrustEnergy =
                planetColumns::computePlanetColumnBalance(columns).crustInternalEnergyJoules;

            if (currentTest.verbose) {
                std::printf("  [sea-ice] frozenCols=%u iceFrac=%.3f polarH=%.2f m freeboard=%.3f m "
                            "dE_freeze=%.3e J dE_thaw=%.3e J\n",
                            freezeResult.iceCoveredColumnCount, freezeResult.seaIceAreaFraction, polarIceThickness,
                            polarFreeboard, afterFreezeCrustEnergy - beforeFreezeCrustEnergy,
                            afterThawCrustEnergy - beforeThawCrustEnergy);
            }
            const double expectedSeawaterDraftRatio = columnHydrosphere::seaIceDensityKilogramsPerCubicMeter /
                                                      columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter;
            const double expectedSeawaterFreeboardRatio = 1.0 - expectedSeawaterDraftRatio;
            const double referenceFloeFreeboardMeters = columnHydrosphere::computeSeaIceFreeboardMeters(
                1.6 * grid.cellAreasSquareMeters[polarWetCell] * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter,
                grid.cellAreasSquareMeters[polarWetCell]);
            requireSimulationCondition(
                failures,
                freezeVerified.has_value() && thawVerified.has_value() && frozenPolarIceFraction == 1.0 &&
                    frozenPolarIceMass > 0.0 && polarIceThickness > 1.5 && polarIceThickness < 10.0 &&
                    std::abs(columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter - 1025.0) < 1.0e-12 &&
                    std::abs(columnHydrosphere::archimedesSeaIceDraftRatio - expectedSeawaterDraftRatio) < 1.0e-15 &&
                    std::abs(columnHydrosphere::archimedesSeaIceFreeboardRatio - expectedSeawaterFreeboardRatio) <
                        1.0e-15 &&
                    columnHydrosphere::archimedesSeaIceFreeboardRatio > 0.105 &&
                    columnHydrosphere::archimedesSeaIceFreeboardRatio < 0.106 &&
                    std::abs(referenceFloeFreeboardMeters - 1.6 * expectedSeawaterFreeboardRatio) < 1.0e-12 &&
                    std::abs(polarFreeboard - polarIceThickness * columnHydrosphere::archimedesSeaIceFreeboardRatio) <
                        1.0e-12 &&
                    frozenEquatorialIceFraction == 0.0 && frozenEquatorialIceMass == 0.0 &&
                    frozenDrySubZeroIceFraction == 0.0 && frozenDrySubZeroIceMass == 0.0 &&
                    columns.surfaceIceFraction[polarWetCell] == 0.0 &&
                    columns.surfaceIceMassKilograms[polarWetCell] == 0.0 &&
                    std::abs(freezeResult.fusionLatentEnergyIntoCrustJoules - expectedFusionEnergy) <=
                        1.0e-7 * expectedFusionEnergy &&
                    std::abs((afterFreezeCrustEnergy - beforeFreezeCrustEnergy) - expectedFusionEnergy) <=
                        1.0e-6 * expectedFusionEnergy &&
                    thawResult.totalSeaIceMassKilograms == 0.0 && thawResult.iceCoveredColumnCount == 0U &&
                    std::abs(thawResult.fusionLatentEnergyIntoCrustJoules + expectedFusionEnergy) <=
                        1.0e-7 * expectedFusionEnergy &&
                    std::abs((afterThawCrustEnergy - beforeThawCrustEnergy) + expectedFusionEnergy) <=
                        1.0e-6 * expectedFusionEnergy,
                "Sea ice freezes polar oceans to Maykut-Untersteiner thickness with exact seawater Archimedes "
                "freeboard (~10.57%), keeps equatorial oceans liquid and dry freezing basins at exact 0.0 kg ice, and "
                "conserves exact Feistel & Wagner (2006) fusion latent heat across freeze and thaw");
        }
    }

    // 12. Budyko-Sellers-Perovich ice-albedo thermal feedback & Hess's-law sublimation of frozen sea ice.
    {
        const double dryBasaltAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 0.0, 0.0, 250.0);
        const double openOceanAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 1000.0, 0.0, 288.0);
        const double meltingSeaIceAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 1000.0, 1.0, 271.35);
        const double coldSnowIceAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 1000.0, 1.0, 250.0);

        auto frozenPlanet = buildTemperateSolidPlanet(2U, false, true);
        auto openOceanPlanet = buildTemperateSolidPlanet(2U, false, true);
        if (frozenPlanet && openOceanPlanet) {
            const auto& grid = *frozenPlanet->grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < frozenPlanet->columnCount(); ++cellIndex) {
                const double cellWater = 1000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                frozenPlanet->waterMassKilograms[cellIndex] = cellWater;
                frozenPlanet->surfaceIceMassKilograms[cellIndex] = 0.01 * cellWater;
                frozenPlanet->surfaceIceFraction[cellIndex] = 1.0;
                openOceanPlanet->waterMassKilograms[cellIndex] = cellWater;
                openOceanPlanet->surfaceIceMassKilograms[cellIndex] = 0.0;
                openOceanPlanet->surfaceIceFraction[cellIndex] = 0.0;
            }
            refreshCrustAndVolatileEnergyForTemperature(*frozenPlanet, 255.0, 255.0);
            refreshCrustAndVolatileEnergyForTemperature(*openOceanPlanet, 255.0, 255.0);
            const time::PhysicalInterval thermalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(5.0e4 * chronology::secondsPerJulianYear)},
            };
            auto frozenThermal = columnThermal::evolveColumnThermal(*frozenPlanet, thermalInterval, {}, nullptr);
            auto openThermal = columnThermal::evolveColumnThermal(*openOceanPlanet, thermalInterval, {}, nullptr);
            const double frozenMeanTemperature =
                planetColumns::computePlanetColumnBalance(*frozenPlanet).meanSurfaceTemperatureKelvin;
            const double openMeanTemperature =
                planetColumns::computePlanetColumnBalance(*openOceanPlanet).meanSurfaceTemperatureKelvin;

            const double frozenSolarInput = frozenPlanet->cumulativeSolarInputEnergyJoules +
                                            frozenPlanet->cumulativeSolarInputEnergyCompensationJoules;
            const double openSolarInput = openOceanPlanet->cumulativeSolarInputEnergyJoules +
                                          openOceanPlanet->cumulativeSolarInputEnergyCompensationJoules;

            requireSimulationCondition(
                failures,
                std::abs(dryBasaltAlbedo - 0.08) < 1.0e-12 && std::abs(openOceanAlbedo - 0.06) < 1.0e-12 &&
                    std::abs(meltingSeaIceAlbedo - 0.50) < 1.0e-12 && std::abs(coldSnowIceAlbedo - 0.62) < 1.0e-12 &&
                    frozenThermal.has_value() && openThermal.has_value() && frozenSolarInput < 0.45 * openSolarInput &&
                    frozenMeanTemperature < openMeanTemperature - 20.0,
                "Budyko-Sellers-Perovich sea-ice albedo (0.62 vs open ocean 0.06) cuts absorbed solar flux > 55% and "
                "cools frozen oceans significantly below identical open-ocean controls");
        }

        // Full boiling from a frozen sea-ice state must satisfy Hess's law (L_s = L_v + L_f) with exact closure:
        // at supercritical 1400 K where L_v == 0, crust cooling equals exact previousIceMass * L_f and volatile energy
        // matches computeVolatileReservoirTargetEnergyJoules(..., 0.0, 0.0).
        auto frozenBoilPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (frozenBoilPlanet) {
            auto& columns = *frozenBoilPlanet;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                columns.waterMassKilograms[cellIndex] = 1.0e15;
                columns.surfaceIceMassKilograms[cellIndex] = 5.0e14;
                columns.surfaceIceFraction[cellIndex] = 1.0;
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 1400.0, 1400.0);
            const double initialIceMass = columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns);
            const double expectedFusionHeatFromCrust =
                initialIceMass * columnHydrosphere::waterLatentHeatOfFusionJoulesPerKilogram;
            const double beforeBoilCrustEnergy =
                planetColumns::computePlanetColumnBalance(columns).crustInternalEnergyJoules;
            const auto beforeBoil = columns;
            const time::PhysicalInterval interval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{86400}};
            auto boiled = columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeBoil, columns);
            const auto afterBalance = planetColumns::computePlanetColumnBalance(columns);
            const double expectedVolatileTarget = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                columns.atmosphere, 1400.0, afterBalance.meanMantleTemperatureKelvin, 0.0, 0.0);
            const double actualCrustCooling = beforeBoilCrustEnergy - afterBalance.crustInternalEnergyJoules;
            requireSimulationCondition(
                failures,
                boiled.has_value() && verified.has_value() &&
                    columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns) == 0.0 &&
                    boiled->iceCoveredColumnCount == 0U &&
                    std::abs(actualCrustCooling - expectedFusionHeatFromCrust) <=
                        1.0e-6 * expectedFusionHeatFromCrust &&
                    std::abs(columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules - expectedVolatileTarget) <=
                        1.0e-6 * expectedVolatileTarget,
                "Superheated vaporization of frozen sea ice obeys Hess's-law energy closure and leaves 0.0 kg ice");
        }
    }

    // 13. Exact 1T == 4T bitwise parity of evaluateColumnSeaIce & conservative North (1975) meridional transport
    //     warming polar sea-ice caps while conserving exact global absorbed solar power across multi-substep
    //     multi-bar icy atmospheres.
    {
        auto parityBase = buildTemperateSolidPlanet(2U, true, false);
        if (parityBase) {
            const auto& grid = *parityBase->grid;
            std::uint32_t polarCell = 0U;
            std::uint32_t equatorialCell = 0U;
            double maximumAbsoluteSineLatitude = -1.0;
            double minimumAbsoluteSineLatitude = 2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < parityBase->columnCount(); ++cellIndex) {
                const double absoluteSineLatitude = std::abs(grid.cellDirections[cellIndex].coordinateY);
                const double cellWater = 1000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                parityBase->waterMassKilograms[cellIndex] = cellWater;
                parityBase->surfaceTemperatureKelvin[cellIndex] = 295.0 - 45.0 * absoluteSineLatitude;
                if (absoluteSineLatitude > maximumAbsoluteSineLatitude) {
                    maximumAbsoluteSineLatitude = absoluteSineLatitude;
                    polarCell = cellIndex;
                }
                if (absoluteSineLatitude < minimumAbsoluteSineLatitude) {
                    minimumAbsoluteSineLatitude = absoluteSineLatitude;
                    equatorialCell = cellIndex;
                }
            }
            parityBase->atmosphere.atmosphericNitrogenMassKilograms = 5.1e18;
            const double surfaceArea = 4.0 * std::numbers::pi * parityBase->parameters.referenceRadiusMeters *
                                       parityBase->parameters.referenceRadiusMeters;
            columnAtmosphere::refreshDerivedAtmosphereState(
                parityBase->atmosphere, parityBase->parameters.surfaceGravityMetersPerSecondSquared, surfaceArea, 280.0,
                0.08, columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(*parityBase));

            auto singleThreadColumns = *parityBase;
            auto fourThreadColumns = *parityBase;
            core::WorkQueue workQueue(4U);
            const auto singleResult = columnHydrosphere::evaluateColumnSeaIce(singleThreadColumns, 0.0, nullptr);
            const auto fourResult = columnHydrosphere::evaluateColumnSeaIce(fourThreadColumns, 0.0, &workQueue);

            bool bitwiseMatch = singleResult.iceCoveredColumnCount == fourResult.iceCoveredColumnCount &&
                                std::bit_cast<std::uint64_t>(singleResult.totalSeaIceMassKilograms) ==
                                    std::bit_cast<std::uint64_t>(fourResult.totalSeaIceMassKilograms) &&
                                std::bit_cast<std::uint64_t>(singleResult.seaIceAreaFraction) ==
                                    std::bit_cast<std::uint64_t>(fourResult.seaIceAreaFraction) &&
                                std::bit_cast<std::uint64_t>(singleResult.fusionLatentEnergyIntoCrustJoules) ==
                                    std::bit_cast<std::uint64_t>(fourResult.fusionLatentEnergyIntoCrustJoules) &&
                                std::bit_cast<std::uint64_t>(
                                    singleThreadColumns.atmosphere.volatileAndAtmosphereInternalEnergyJoules) ==
                                    std::bit_cast<std::uint64_t>(
                                        fourThreadColumns.atmosphere.volatileAndAtmosphereInternalEnergyJoules);
            for (std::uint32_t cellIndex = 0U; cellIndex < singleThreadColumns.columnCount() && bitwiseMatch;
                 ++cellIndex) {
                bitwiseMatch = std::bit_cast<std::uint64_t>(singleThreadColumns.surfaceIceMassKilograms[cellIndex]) ==
                                   std::bit_cast<std::uint64_t>(fourThreadColumns.surfaceIceMassKilograms[cellIndex]) &&
                               std::bit_cast<std::uint64_t>(singleThreadColumns.surfaceIceFraction[cellIndex]) ==
                                   std::bit_cast<std::uint64_t>(fourThreadColumns.surfaceIceFraction[cellIndex]) &&
                               std::bit_cast<std::uint64_t>(singleThreadColumns.crustInternalEnergyJoules[cellIndex]) ==
                                   std::bit_cast<std::uint64_t>(fourThreadColumns.crustInternalEnergyJoules[cellIndex]);
            }

            // Compare atmospheric meridional transport (M > 0) vs zero-transport vacuum control on identical sea-ice
            // distribution, and check exact global absorbed solar power equality on a dense 10-bar icy world where the
            // 0.72 effective albedo cap binds locally on polar ice while global mean stays below 0.72.
            auto atmosphereTransport = singleThreadColumns;
            auto vacuumControl = singleThreadColumns;
            vacuumControl.parameters.enableAtmosphere = false;
            vacuumControl.atmosphere = {};
            const time::PhysicalInterval shortStep{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(1000.0 * chronology::secondsPerJulianYear)},
            };
            auto atmosphereThermal = columnThermal::evolveColumnThermal(atmosphereTransport, shortStep, {}, nullptr);
            auto vacuumThermal = columnThermal::evolveColumnThermal(vacuumControl, shortStep, {}, nullptr);

            const double polarWarmingDelta = atmosphereTransport.surfaceTemperatureKelvin[polarCell] -
                                             vacuumControl.surfaceTemperatureKelvin[polarCell];
            const double atmosphereContrast = atmosphereTransport.surfaceTemperatureKelvin[equatorialCell] -
                                              atmosphereTransport.surfaceTemperatureKelvin[polarCell];
            const double vacuumContrast = vacuumControl.surfaceTemperatureKelvin[equatorialCell] -
                                          vacuumControl.surfaceTemperatureKelvin[polarCell];

            // Multi-bar icy world global solar conservation check: exact single-substep absorbed energy under
            // M > 0 must match analytical 0.25 * S * A_planet * (1 - A_eff) * dt to machine precision (< 1e-12).
            auto denseIcyWorld = singleThreadColumns;
            denseIcyWorld.atmosphere.atmosphericCarbonDioxideMassKilograms = 5.0e19;
            denseIcyWorld.atmosphere.atmosphericNitrogenMassKilograms = 5.0e19;
            const auto denseSurfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(denseIcyWorld, nullptr);
            columnAtmosphere::refreshDerivedAtmosphereState(
                denseIcyWorld.atmosphere, denseIcyWorld.parameters.surfaceGravityMetersPerSecondSquared,
                denseSurfaceSummary.totalSurfaceAreaSquareMeters, denseSurfaceSummary.meanSurfaceTemperatureKelvin,
                denseSurfaceSummary.meanBareBondAlbedo, denseSurfaceSummary.totalSpatialSurfaceWaterMassKilograms);
            const auto denseRadiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                denseIcyWorld.atmosphere, denseIcyWorld.parameters.surfaceGravityMetersPerSecondSquared,
                denseSurfaceSummary.meanSurfaceTemperatureKelvin, denseSurfaceSummary.meanBareBondAlbedo,
                denseSurfaceSummary.totalSpatialSurfaceWaterMassKilograms);
            const time::PhysicalInterval singleDayStep{.beginSeconds = time::ExactSeconds{0},
                                                       .durationSeconds = time::ExactSeconds{86400}};
            const double solarBefore = denseIcyWorld.cumulativeSolarInputEnergyJoules +
                                       denseIcyWorld.cumulativeSolarInputEnergyCompensationJoules;
            auto denseThermal = columnThermal::evolveColumnThermal(denseIcyWorld, singleDayStep, {}, nullptr);
            const double solarAfter = denseIcyWorld.cumulativeSolarInputEnergyJoules +
                                      denseIcyWorld.cumulativeSolarInputEnergyCompensationJoules;
            const double observedGlobalSolar = solarAfter - solarBefore;
            const double solarConstant = columnThermal::solarConstantAtElapsedSeconds(
                denseIcyWorld.parameters.presentSolarConstantWattsPerSquareMeter, 43200.0);
            const double expectedGlobalSolar = 0.25 * solarConstant * denseSurfaceSummary.totalSurfaceAreaSquareMeters *
                                               (1.0 - denseRadiative.effectiveBondAlbedo) * 86400.0;
            const double solarRelativeError =
                std::abs(observedGlobalSolar - expectedGlobalSolar) / std::max(expectedGlobalSolar, 1.0);

            requireSimulationCondition(
                failures,
                bitwiseMatch && singleResult.iceCoveredColumnCount > 0U && atmosphereThermal.has_value() &&
                    vacuumThermal.has_value() && polarWarmingDelta > 5.0 && atmosphereContrast < vacuumContrast - 5.0 &&
                    denseThermal.has_value() && denseIcyWorld.atmosphere.surfacePressurePascals > 1.0e6 &&
                    solarRelativeError < 1.0e-12,
                "evaluateColumnSeaIce achieves exact 1T == 4T bitwise parity and North (1975) meridional transport "
                "warms polar sea-ice caps while conserving exact global absorbed solar power");
        }
    }

    // 14. Snowball-onset coupled local fusion fixed-point stability (no period-2 freeze-thaw limit cycle) and strict
    //     post-transfer local thermal isolation (distant freezing cells at 244 K never superheat a 272.5 K marginal
    //     cell above freezing or warm an ice-free 274 K cell).
    {
        auto snowballPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (snowballPlanet) {
            auto& columns = *snowballPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                columns.waterMassKilograms[cellIndex] = 2700.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                columns.basalHeatFluxWattsPerSquareMeter[cellIndex] = 0.06;
            }
            refreshCrustAndVolatileEnergyForTemperature(columns, 244.0, 244.0);
            // Place cell 0 just below freezing (local equilibrium stays below 273.15 K) and cell 1 above freezing
            // (must remain strictly ice-free at exact 274.0 K with zero distant latent-heat leakage).
            columns.surfaceTemperatureKelvin[0U] = 272.5;
            columns.surfaceTemperatureKelvin[1U] = 274.0;
            const auto beforeFirst = columns;
            const auto firstPass = columnHydrosphere::evaluateColumnSeaIce(columns, 0.0, nullptr);
            const auto firstVerified = planetColumns::verifyPlanetColumnStep(beforeFirst, columns);
            const auto beforeSecond = columns;
            const auto secondPass =
                columnHydrosphere::evaluateColumnSeaIce(columns, firstPass.totalSeaIceMassKilograms, nullptr);
            const auto secondVerified = planetColumns::verifyPlanetColumnStep(beforeSecond, columns);

            bool warmCellsStrictlyIceFree = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.surfaceTemperatureKelvin[cellIndex] >=
                        columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin &&
                    (columns.surfaceIceMassKilograms[cellIndex] != 0.0 ||
                     columns.surfaceIceFraction[cellIndex] != 0.0)) {
                    warmCellsStrictlyIceFree = false;
                }
            }
            const double iceMassDrift =
                std::abs(secondPass.totalSeaIceMassKilograms - firstPass.totalSeaIceMassKilograms);
            requireSimulationCondition(
                failures,
                firstVerified.has_value() && secondVerified.has_value() && firstPass.totalSeaIceMassKilograms > 0.0 &&
                    firstPass.fusionLatentEnergyIntoCrustJoules > 0.0 &&
                    std::abs(secondPass.fusionLatentEnergyIntoCrustJoules) <=
                        1.0e-6 * firstPass.fusionLatentEnergyIntoCrustJoules &&
                    iceMassDrift <= 1.0e-6 * firstPass.totalSeaIceMassKilograms &&
                    columns.surfaceTemperatureKelvin[0U] > 272.5 &&
                    columns.surfaceTemperatureKelvin[0U] < columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin &&
                    columns.surfaceTemperatureKelvin[1U] == 274.0 && columns.surfaceIceMassKilograms[1U] == 0.0 &&
                    warmCellsStrictlyIceFree,
                "Snowball-onset local sea-ice fusion solver converges idempotently without limit-cycle oscillation, "
                "isolates warm ice-free columns, and keeps all post-transfer cells at >= 273.15 K strictly ice-free");
        }
    }

    // 15. Secular XUV water escape from a frozen sea-ice ocean deducts exact stored ice enthalpy (h_cond - L_f) so
    //     remaining volatile enthalpy stays in exact Hess's-law balance with zero crust latent-heat siphon.
    {
        auto escapingIcePlanet = buildTemperateSolidPlanet(2U, true, true);
        if (escapingIcePlanet) {
            auto& columns = *escapingIcePlanet;
            const auto& grid = *columns.grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                const double cellWater = 50.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                columns.waterMassKilograms[cellIndex] = cellWater;
                columns.surfaceIceMassKilograms[cellIndex] = cellWater;
                columns.surfaceIceFraction[cellIndex] = 1.0;
            }
            columns.atmosphere.atmosphericWaterVaporMassKilograms = 1.0e16;
            columns.atmosphere.atmosphericNitrogenMassKilograms = 0.0;
            refreshCrustAndVolatileEnergyForTemperature(columns, 250.0, 250.0);
            const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
            columnAtmosphere::refreshDerivedAtmosphereState(
                columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
                surfaceSummary.totalSurfaceAreaSquareMeters, surfaceSummary.meanSurfaceTemperatureKelvin,
                surfaceSummary.meanBareBondAlbedo, surfaceSummary.totalSpatialSurfaceWaterMassKilograms);

            const double initialIceMass = columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns);
            const double initialVaporMass = columns.atmosphere.atmosphericWaterVaporMassKilograms;
            const auto beforeEscape = columns;
            const double beforeEscapedEnergy = columns.atmosphere.cumulativeEscapedAtmosphericEnergyJoules;
            const time::PhysicalInterval escapeInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
            };
            const double escapedMass =
                columnAtmosphere::applySecularAtmosphericEscape(columns, surfaceSummary, escapeInterval, nullptr);
            const double remainingWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
            const double remainingIceMass = columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns);
            const double lostIceMass = initialIceMass - remainingIceMass;
            const double lostVaporMass = initialVaporMass - columns.atmosphere.atmosphericWaterVaporMassKilograms;
            const double escapedEnergyDelta =
                columns.atmosphere.cumulativeEscapedAtmosphericEnergyJoules - beforeEscapedEnergy;
            const double expectedEscapedEnthalpy =
                lostVaporMass * columnAtmosphere::computeWaterVaporSpecificEnthalpyJoulesPerKilogram(250.0) +
                lostIceMass * (columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(250.0) -
                               columnHydrosphere::waterLatentHeatOfFusionJoulesPerKilogram);
            const double expectedRemainingVolatileEnergy = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                columns.atmosphere, 250.0, surfaceSummary.meanMantleTemperatureKelvin, remainingWaterMass,
                remainingIceMass);
            const auto verified = planetColumns::verifyPlanetColumnStep(beforeEscape, columns);
            requireSimulationCondition(
                failures,
                verified.has_value() && escapedMass > 0.0 && lostIceMass > 0.0 &&
                    std::abs(escapedEnergyDelta - expectedEscapedEnthalpy) <= 1.0e-12 * expectedEscapedEnthalpy &&
                    std::abs(columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -
                             expectedRemainingVolatileEnergy) <= 1.0e-12 * expectedRemainingVolatileEnergy,
                "Secular XUV water escape from frozen sea ice deducts exact stored ice enthalpy (h_cond - L_f) with "
                "zero spurious crust latent-heat siphon");
        }
    }

    // 16. Slice T1B all-column surface wind field (land + ocean + vacuum control + 1T == 4T bitwise parity).
    {
        auto windPlanet = buildTemperateSolidPlanet(2U, true, false);
        if (windPlanet) {
            auto& columns = *windPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (grid.cellDirections[cellIndex].coordinateX > 0.25) {
                    columns.waterMassKilograms[cellIndex] =
                        1000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
            }
            const auto beforeColumns = columns;
            core::WorkQueue workQueue(4U);
            const auto windSingle = columnHydrosphere::evaluatePlanetarySurfaceWindField(columns);
            const auto windMulti = columnHydrosphere::evaluatePlanetarySurfaceWindField(
                columns, static_cast<double>(chronology::planetGenerationEnd.epochSeconds), &workQueue);
            const auto oceanWindField = columnHydrosphere::evaluatePlanetaryOceanWindAndFetch(
                columns, static_cast<double>(chronology::planetGenerationEnd.epochSeconds), nullptr);

            bool allWindConsistent = windSingle.windSpeedTenMetersPerSecond.size() == cellCount &&
                                     windSingle.windEastMetersPerSecond == windMulti.windEastMetersPerSecond &&
                                     windSingle.windNorthMetersPerSecond == windMulti.windNorthMetersPerSecond &&
                                     windSingle.windSpeedTenMetersPerSecond == windMulti.windSpeedTenMetersPerSecond;
            std::uint32_t positiveLandCount = 0U;
            std::uint32_t positiveOceanCount = 0U;
            bool sawTradeEasterlies = false;
            bool sawMidLatitudeWesterlies = false;
            double maximumOceanSpeedDifference = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double east = static_cast<double>(windSingle.windEastMetersPerSecond[cellIndex]);
                const double north = static_cast<double>(windSingle.windNorthMetersPerSecond[cellIndex]);
                const double speed = static_cast<double>(windSingle.windSpeedTenMetersPerSecond[cellIndex]);
                if (!std::isfinite(speed) || std::abs(std::hypot(east, north) - speed) > 1.0e-4) {
                    allWindConsistent = false;
                }
                if (columns.waterMassKilograms[cellIndex] > 0.0) {
                    if (speed > 0.5) {
                        ++positiveOceanCount;
                    }
                    maximumOceanSpeedDifference = std::max(
                        maximumOceanSpeedDifference,
                        std::abs(speed - static_cast<double>(
                                             oceanWindField.columnSamples[cellIndex].windSpeedTenMetersPerSecond)));
                } else if (speed > 0.5) {
                    ++positiveLandCount;
                }
                const double absoluteLatitudeDegrees =
                    std::asin(std::clamp(std::abs(grid.cellDirections[cellIndex].coordinateY), 0.0, 1.0)) *
                    (180.0 / std::numbers::pi);
                if (absoluteLatitudeDegrees < 18.0 && east < -1.0) {
                    sawTradeEasterlies = true;
                }
                if (absoluteLatitudeDegrees > 42.0 && absoluteLatitudeDegrees < 56.0 && east > 1.0) {
                    sawMidLatitudeWesterlies = true;
                }
            }

            auto vacuumPlanet = columns;
            vacuumPlanet.atmosphere.surfacePressurePascals = 0.0;
            const auto vacuumWind = columnHydrosphere::evaluatePlanetarySurfaceWindField(vacuumPlanet);
            bool vacuumStrictlyZero = vacuumWind.windSpeedTenMetersPerSecond.size() == cellCount;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (vacuumWind.windEastMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumWind.windNorthMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumWind.windSpeedTenMetersPerSecond[cellIndex] != 0.0f) {
                    vacuumStrictlyZero = false;
                }
            }

            requireSimulationCondition(
                failures,
                allWindConsistent && bitwiseColumnsWaterAndElevationEqual(beforeColumns, columns) &&
                    positiveLandCount > 50U && positiveOceanCount > 30U && sawTradeEasterlies &&
                    sawMidLatitudeWesterlies && maximumOceanSpeedDifference < 1.0e-4 && vacuumStrictlyZero,
                "All-column planetary surface wind field evaluates land & ocean winds with trade/westerly belts, "
                "matches ocean wind field, preserves 1T == 4T parity without mutation, and zeroes cleanly in vacuum");
        }
    }

    // 17. Slice T1B exact drainage conservation on a sloped planet + overflowing humid closed basin spill routing.
    {
        auto slopedPlanet = buildTemperateSolidPlanet(2U, true, true);
        if (slopedPlanet) {
            auto& columns = *slopedPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();

            std::uint32_t lowestCellIndex = 0U;
            double lowestElevationMeters = std::numeric_limits<double>::infinity();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                columns.elevationMeters[cellIndex] = 4000.0 * (1.0 - grid.cellDirections[cellIndex].coordinateX);
                columns.waterMassKilograms[cellIndex] = 0.0;
                if (columns.elevationMeters[cellIndex] < lowestElevationMeters) {
                    lowestElevationMeters = columns.elevationMeters[cellIndex];
                    lowestCellIndex = cellIndex;
                }
            }
            // Flood the bottom ocean basin (lowest ~10% of the sphere) so uniform humid rain drains into it.
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (grid.cellDirections[cellIndex].coordinateX > 0.72 || cellIndex == lowestCellIndex) {
                    columns.waterMassKilograms[cellIndex] =
                        500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
            }

            const auto beforeColumns = columns;
            core::WorkQueue workQueue(4U);
            const auto drainageSingle = columnHydrosphere::evaluateColumnHydrologicDrainage(columns, nullptr);
            const auto drainageMulti = columnHydrosphere::evaluateColumnHydrologicDrainage(columns, &workQueue);
            const auto mergeTree = columnHydrosphere::buildDepressionMergeTree(grid, columns.elevationMeters);

            std::vector<double> incomingCatchmentArea(cellCount, 0.0);
            std::vector<double> incomingRunoffDischarge(cellCount, 0.0);
            world::CompensatedSum totalSubaerialNetRunoffSum{};
            world::CompensatedSum totalStandingWaterSinkSum{};
            bool flowVectorsValid = true;
            bool allPositiveNetRunoff = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const bool standingWater = columns.waterMassKilograms[cellIndex] > 0.0;
                const double cellArea = grid.cellAreasSquareMeters[cellIndex];
                const double netRunoff = static_cast<double>(drainageSingle.netRunoffSurplusMetersPerSecond[cellIndex]);
                const double flowEast = static_cast<double>(drainageSingle.downhillFlowEast[cellIndex]);
                const double flowNorth = static_cast<double>(drainageSingle.downhillFlowNorth[cellIndex]);
                const double flowLength = std::hypot(flowEast, flowNorth);
                if (standingWater) {
                    world::accumulate(
                        totalStandingWaterSinkSum,
                        static_cast<double>(drainageSingle.runoffDischargeCubicMetersPerSecond[cellIndex]));
                    if (flowEast != 0.0 || flowNorth != 0.0) {
                        flowVectorsValid = false;
                    }
                } else {
                    if (!(netRunoff > 0.0)) {
                        allPositiveNetRunoff = false;
                    }
                    world::accumulate(totalSubaerialNetRunoffSum, cellArea * netRunoff);
                    const std::uint32_t receiver = mergeTree.downslopeReceiverCellIndices[cellIndex];
                    if (receiver != cellIndex) {
                        incomingCatchmentArea[receiver] +=
                            static_cast<double>(drainageSingle.catchmentAreaSquareMeters[cellIndex]);
                        incomingRunoffDischarge[receiver] +=
                            static_cast<double>(drainageSingle.runoffDischargeCubicMetersPerSecond[cellIndex]);
                        if (std::abs(flowLength - 1.0) > 1.0e-5) {
                            flowVectorsValid = false;
                        }
                    } else if (flowEast != 0.0 || flowNorth != 0.0) {
                        flowVectorsValid = false;
                    }
                }
            }

            bool allDrainageInequalitiesHold = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double cellArea = grid.cellAreasSquareMeters[cellIndex];
                const double expectedMinimumArea = cellArea + incomingCatchmentArea[cellIndex];
                const double localRunoff =
                    columns.waterMassKilograms[cellIndex] > 0.0
                        ? 0.0
                        : (cellArea * static_cast<double>(drainageSingle.netRunoffSurplusMetersPerSecond[cellIndex]));
                const double expectedMinimumDischarge = localRunoff + incomingRunoffDischarge[cellIndex];
                const double actualArea = static_cast<double>(drainageSingle.catchmentAreaSquareMeters[cellIndex]);
                const double actualDischarge =
                    static_cast<double>(drainageSingle.runoffDischargeCubicMetersPerSecond[cellIndex]);
                if (actualArea < expectedMinimumArea * (1.0 - 1.0e-5) ||
                    actualDischarge < expectedMinimumDischarge * (1.0 - 1.0e-5)) {
                    allDrainageInequalitiesHold = false;
                }
            }

            const double totalSubaerialNetRunoff = world::combined(totalSubaerialNetRunoffSum);
            const double totalSinkDischarge = world::combined(totalStandingWaterSinkSum);
            const double conservationRelativeError =
                std::abs(totalSinkDischarge - totalSubaerialNetRunoff) / std::max(totalSubaerialNetRunoff, 1.0e-12);

            // Carve a perched humid closed depression on the wet coastal flank (near the ocean so P_gross > E_pot)
            // and verify spill-saddle overflow transfers 100% of its runoff into the ocean with 0.0 evaporite.
            auto perchedBasinPlanet = columns;
            std::uint32_t perchedPitCell = 0U;
            double bestPerchedCoordinate = -2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.waterMassKilograms[cellIndex] == 0.0 &&
                    grid.cellDirections[cellIndex].coordinateX > bestPerchedCoordinate &&
                    grid.cellDirections[cellIndex].coordinateX < 0.65) {
                    bestPerchedCoordinate = grid.cellDirections[cellIndex].coordinateX;
                    perchedPitCell = cellIndex;
                }
            }
            perchedBasinPlanet.elevationMeters[perchedPitCell] -= 900.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.waterMassKilograms[cellIndex] == 0.0) {
                    perchedBasinPlanet.surfaceTemperatureKelvin[cellIndex] = 274.0;
                } else {
                    perchedBasinPlanet.surfaceTemperatureKelvin[cellIndex] = 305.0;
                }
            }
            const auto perchedDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(perchedBasinPlanet);
            world::CompensatedSum perchedNetRunoffSum{};
            world::CompensatedSum perchedOceanSinkSum{};
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (perchedBasinPlanet.waterMassKilograms[cellIndex] > 0.0) {
                    world::accumulate(
                        perchedOceanSinkSum,
                        static_cast<double>(perchedDrainage.runoffDischargeCubicMetersPerSecond[cellIndex]));
                } else {
                    world::accumulate(
                        perchedNetRunoffSum,
                        grid.cellAreasSquareMeters[cellIndex] *
                            static_cast<double>(perchedDrainage.netRunoffSurplusMetersPerSecond[cellIndex]));
                }
            }
            const double perchedNetRunoff = world::combined(perchedNetRunoffSum);
            const double perchedOceanSink = world::combined(perchedOceanSinkSum);
            const double perchedSpillRelativeError =
                std::abs(perchedOceanSink - perchedNetRunoff) / std::max(perchedNetRunoff, 1.0e-12);
            if (currentTest.verbose) {
                std::printf("  [t1b-drainage] posNet=%d flowOk=%d ineqOk=%d err=%.2e perchedErr=%.2e perchedPhi=%.2f "
                            "perchedEvap=%.2f\n",
                            static_cast<int>(allPositiveNetRunoff), static_cast<int>(flowVectorsValid),
                            static_cast<int>(allDrainageInequalitiesHold), conservationRelativeError,
                            perchedSpillRelativeError, perchedDrainage.budykoAridityIndex[perchedPitCell],
                            perchedDrainage.closedBasinEvaporiteIndex[perchedPitCell]);
            }

            requireSimulationCondition(
                failures,
                bitwiseColumnsWaterAndElevationEqual(beforeColumns, columns) &&
                    drainageSingle.catchmentAreaSquareMeters == drainageMulti.catchmentAreaSquareMeters &&
                    drainageSingle.runoffDischargeCubicMetersPerSecond ==
                        drainageMulti.runoffDischargeCubicMetersPerSecond &&
                    allPositiveNetRunoff && flowVectorsValid && allDrainageInequalitiesHold &&
                    totalSubaerialNetRunoff > 0.0 && conservationRelativeError < 1.0e-4 &&
                    perchedSpillRelativeError < 1.0e-4 &&
                    perchedDrainage.closedBasinEvaporiteIndex[perchedPitCell] == 0.0f,
                "Sloped planet satisfies exact steepest-descent drainage inequalities, unit flow vectors, 1T == 4T "
                "parity, zero mutation, and overflowing humid closed-basin spill conservation");
        }
    }

    // 18. Slice T1B orographic rain shadow (windward > leeward P_gross & leeward > windward Budyko aridity) and
    //     subtropical closed-basin evaporite index vs dry/vacuum controls.
    {
        auto orographicPlanet = buildTemperateSolidPlanet(3U, true, false);
        if (orographicPlanet) {
            auto& columns = *orographicPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            // Sculpt a meridional mountain ridge along x == 0, z > 0 in mid-latitude westerlies (35..58 deg) with
            // uniform warm wet ocean away from the ridge.
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double longitudeOffset =
                    std::atan2(direction.coordinateX, std::max(direction.coordinateZ, 1.0e-6));
                const double absoluteLatitudeDegrees =
                    std::asin(std::clamp(std::abs(direction.coordinateY), 0.0, 1.0)) * (180.0 / std::numbers::pi);
                if (direction.coordinateZ > 0.2 && absoluteLatitudeDegrees > 30.0 && absoluteLatitudeDegrees < 62.0 &&
                    std::abs(longitudeOffset) < 0.45) {
                    const double ridgeProfile = std::exp(-0.5 * (longitudeOffset / 0.14) * (longitudeOffset / 0.14));
                    columns.elevationMeters[cellIndex] = 4500.0 * ridgeProfile;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                } else {
                    columns.elevationMeters[cellIndex] = -1000.0;
                    columns.waterMassKilograms[cellIndex] =
                        1000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
                columns.surfaceTemperatureKelvin[cellIndex] = 285.0;
            }
            const auto drainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns);
            double windwardPrecipitationSum = 0.0;
            double windwardAriditySum = 0.0;
            std::uint32_t windwardCount = 0U;
            double leewardPrecipitationSum = 0.0;
            double leewardAriditySum = 0.0;
            std::uint32_t leewardCount = 0U;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.waterMassKilograms[cellIndex] > 0.0) {
                    continue;
                }
                const auto& direction = grid.cellDirections[cellIndex];
                const double absoluteLatitudeDegrees =
                    std::asin(std::clamp(std::abs(direction.coordinateY), 0.0, 1.0)) * (180.0 / std::numbers::pi);
                if (absoluteLatitudeDegrees < 38.0 || absoluteLatitudeDegrees > 56.0) {
                    continue;
                }
                // In Northern/Southern mid-latitudes (z > 0), east tangent points toward -x (northPole x (0,0,1) =
                // (1,0,0), wait: check east coordinate sign directly via dot(eastTangent, ridgeCenter - cell)!).
                const core::Vector3Double towardCrest =
                    core::subtractVectors(core::Vector3Double{0.0, direction.coordinateY, 1.0}, direction);
                const double crestIsEastward = core::computeDotProduct(towardCrest, grid.cellEastTangents[cellIndex]);
                if (crestIsEastward > 0.08) {
                    windwardPrecipitationSum += drainage.grossPrecipitationMetersPerSecond[cellIndex];
                    windwardAriditySum += drainage.budykoAridityIndex[cellIndex];
                    ++windwardCount;
                } else if (crestIsEastward < -0.08) {
                    leewardPrecipitationSum += drainage.grossPrecipitationMetersPerSecond[cellIndex];
                    leewardAriditySum += drainage.budykoAridityIndex[cellIndex];
                    ++leewardCount;
                }
            }
            const double meanWindwardPrecipitation =
                windwardCount > 0U ? (windwardPrecipitationSum / static_cast<double>(windwardCount)) : 0.0;
            const double meanLeewardPrecipitation =
                leewardCount > 0U ? (leewardPrecipitationSum / static_cast<double>(leewardCount)) : 0.0;
            const double meanWindwardAridity =
                windwardCount > 0U ? (windwardAriditySum / static_cast<double>(windwardCount)) : 0.0;
            const double meanLeewardAridity =
                leewardCount > 0U ? (leewardAriditySum / static_cast<double>(leewardCount)) : 0.0;
            if (currentTest.verbose) {
                std::printf("  [t1b-orographic] windwardN=%u P=%.3e Phi=%.2f leewardN=%u P=%.3e Phi=%.2f\n",
                            windwardCount, meanWindwardPrecipitation, meanWindwardAridity, leewardCount,
                            meanLeewardPrecipitation, meanLeewardAridity);
            }

            requireSimulationCondition(
                failures,
                windwardCount > 4U && leewardCount > 4U &&
                    meanWindwardPrecipitation > 1.35 * meanLeewardPrecipitation &&
                    meanLeewardAridity > 1.35 * meanWindwardAridity && meanWindwardAridity < 1.0 &&
                    meanLeewardAridity > 1.1,
                "Orographic mid-latitude ridge delivers strictly higher windward precipitation and higher leeward "
                "Budyko rain-shadow aridity");
        }

        // Subtropical closed arid depression produces high evaporite index; dry waterless and vacuum planets return 0.
        auto aridEvaporitePlanet = buildTemperateSolidPlanet(2U, true, false);
        if (aridEvaporitePlanet) {
            auto& columns = *aridEvaporitePlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            std::uint32_t subtropicalPitCell = 0U;
            double bestDistance = std::numeric_limits<double>::infinity();
            const double targetSine = std::sin(27.0 * std::numbers::pi / 180.0);
            const double targetCosine = std::cos(27.0 * std::numbers::pi / 180.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double distance =
                    std::hypot(direction.coordinateX - targetCosine, direction.coordinateY - targetSine) +
                    std::abs(direction.coordinateZ);
                if (distance < bestDistance) {
                    bestDistance = distance;
                    subtropicalPitCell = cellIndex;
                }
            }
            const auto& pitDirection = grid.cellDirections[subtropicalPitCell];
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double angle = std::acos(std::clamp(core::computeDotProduct(direction, pitDirection), -1.0, 1.0));
                if (cellIndex == subtropicalPitCell) {
                    columns.elevationMeters[cellIndex] = -800.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                } else if (angle < 0.45) {
                    columns.elevationMeters[cellIndex] = 1800.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                } else {
                    columns.elevationMeters[cellIndex] = -2000.0;
                    columns.waterMassKilograms[cellIndex] =
                        1500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
                columns.surfaceTemperatureKelvin[cellIndex] = 295.0;
            }
            const auto evaporiteDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns);

            auto dryWaterlessPlanet = columns;
            std::fill(dryWaterlessPlanet.waterMassKilograms.begin(), dryWaterlessPlanet.waterMassKilograms.end(), 0.0);
            dryWaterlessPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            dryWaterlessPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            const auto dryDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(dryWaterlessPlanet);

            auto vacuumPlanet = columns;
            vacuumPlanet.atmosphere.surfacePressurePascals = 0.0;
            const auto vacuumDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(vacuumPlanet);

            bool dryStrictlyZero = true;
            bool vacuumStrictlyZero = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (dryDrainage.grossPrecipitationMetersPerSecond[cellIndex] != 0.0f ||
                    dryDrainage.netRunoffSurplusMetersPerSecond[cellIndex] != 0.0f ||
                    dryDrainage.runoffDischargeCubicMetersPerSecond[cellIndex] != 0.0f ||
                    dryDrainage.closedBasinEvaporiteIndex[cellIndex] != 0.0f ||
                    dryDrainage.equilibriumSnowIceFraction[cellIndex] != 0.0f ||
                    dryDrainage.equilibriumGlacierFraction[cellIndex] != 0.0f ||
                    dryDrainage.catchmentAreaSquareMeters[cellIndex] <
                        static_cast<float>(grid.cellAreasSquareMeters[cellIndex]) * 0.9999f) {
                    dryStrictlyZero = false;
                }
                if (vacuumDrainage.grossPrecipitationMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumDrainage.potentialEvaporationMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumDrainage.netRunoffSurplusMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumDrainage.runoffDischargeCubicMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumDrainage.closedBasinEvaporiteIndex[cellIndex] != 0.0f ||
                    vacuumDrainage.equilibriumSnowIceFraction[cellIndex] != 0.0f ||
                    vacuumDrainage.equilibriumGlacierFraction[cellIndex] != 0.0f) {
                    vacuumStrictlyZero = false;
                }
            }
            requireSimulationCondition(
                failures,
                evaporiteDrainage.budykoAridityIndex[subtropicalPitCell] > 2.0f &&
                    evaporiteDrainage.closedBasinEvaporiteIndex[subtropicalPitCell] > 0.5f && dryStrictlyZero &&
                    vacuumStrictlyZero,
                "Arid subtropical endorheic sink produces strong closed-basin evaporite index while dry waterless "
                "and vacuum planets return exact 0.0 hydrologic, evaporite, snow, and glacier fields");
        }

        // Compound two-pit arid endorheic basin (deep sub-pit -600 m spilling across internal saddle into shallower
        // sub-pit -100 m): when the merged compound basin does NOT overflow its outer rim, the true deepest floor
        // (-600 m) retains closedBasinEvaporiteIndex > 0.5f; once the outer rim overflows to ocean, it drops to 0.0f.
        // Also verify Budyko asymptotic limits (+inf -> 1.0, -inf/NaN -> 0.0).
        {
            const double positiveInfinityEvaporativeIndex =
                columnHydrosphere::evaluateBudykoEvaporativeIndex(std::numeric_limits<double>::infinity());
            const double negativeInfinityEvaporativeIndex =
                columnHydrosphere::evaluateBudykoEvaporativeIndex(-std::numeric_limits<double>::infinity());
            const double notANumberEvaporativeIndex =
                columnHydrosphere::evaluateBudykoEvaporativeIndex(std::numeric_limits<double>::quiet_NaN());
            requireSimulationCondition(failures,
                                       positiveInfinityEvaporativeIndex == 1.0 &&
                                           negativeInfinityEvaporativeIndex == 0.0 && notANumberEvaporativeIndex == 0.0,
                                       "Budyko evaporative index returns 1.0 at +infinity and 0.0 at -infinity/NaN");
        }
        auto compoundBasinPlanet = buildTemperateSolidPlanet(3U, true, false);
        if (compoundBasinPlanet) {
            auto& columns = *compoundBasinPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            std::uint32_t deepPitCell = 0U;
            double bestDistance = std::numeric_limits<double>::infinity();
            const double targetSine = std::sin(27.0 * std::numbers::pi / 180.0);
            const double targetCosine = std::cos(27.0 * std::numbers::pi / 180.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double distance =
                    std::hypot(direction.coordinateX - targetCosine, direction.coordinateY - targetSine) +
                    std::abs(direction.coordinateZ);
                if (distance < bestDistance) {
                    bestDistance = distance;
                    deepPitCell = cellIndex;
                }
            }
            const auto areDirectNeighbors = [&](std::uint32_t firstCell, std::uint32_t secondCell) noexcept {
                const std::uint8_t count = grid.cellPolygonVertexCounts[firstCell];
                for (std::uint8_t slot = 0U; slot < count; ++slot) {
                    if (grid.cellNeighborIndices[firstCell][slot] == secondCell) {
                        return true;
                    }
                }
                return false;
            };
            std::uint32_t internalSaddleCell = cellCount;
            std::uint32_t shallowPitCell = cellCount;
            const std::uint8_t deepNeighborCount = grid.cellPolygonVertexCounts[deepPitCell];
            for (std::uint8_t slot = 0U; slot < deepNeighborCount && shallowPitCell == cellCount; ++slot) {
                const std::uint32_t candidateSaddle = grid.cellNeighborIndices[deepPitCell][slot];
                if (candidateSaddle >= cellCount) {
                    continue;
                }
                const std::uint8_t saddleNeighborCount = grid.cellPolygonVertexCounts[candidateSaddle];
                for (std::uint8_t secondSlot = 0U; secondSlot < saddleNeighborCount; ++secondSlot) {
                    const std::uint32_t candidateShallow = grid.cellNeighborIndices[candidateSaddle][secondSlot];
                    if (candidateShallow < cellCount && candidateShallow != deepPitCell &&
                        !areDirectNeighbors(deepPitCell, candidateShallow)) {
                        internalSaddleCell = candidateSaddle;
                        shallowPitCell = candidateShallow;
                        break;
                    }
                }
            }
            const auto& pitDirection = grid.cellDirections[deepPitCell];
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double angle = std::acos(std::clamp(core::computeDotProduct(direction, pitDirection), -1.0, 1.0));
                if (cellIndex == deepPitCell) {
                    columns.elevationMeters[cellIndex] = -600.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 294.0;
                } else if (cellIndex == shallowPitCell) {
                    columns.elevationMeters[cellIndex] = -100.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 294.0;
                } else if (cellIndex == internalSaddleCell) {
                    columns.elevationMeters[cellIndex] = 150.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 294.0;
                } else if (areDirectNeighbors(deepPitCell, cellIndex)) {
                    columns.elevationMeters[cellIndex] = 450.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 274.0;
                } else if (angle < 0.48) {
                    columns.elevationMeters[cellIndex] = 500.0 + 900.0 * (angle / 0.48);
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 302.0;
                } else if (angle < 0.60) {
                    columns.elevationMeters[cellIndex] = 1800.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    columns.surfaceTemperatureKelvin[cellIndex] = 274.0;
                } else {
                    columns.elevationMeters[cellIndex] = -2000.0;
                    columns.waterMassKilograms[cellIndex] =
                        1500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                    columns.surfaceTemperatureKelvin[cellIndex] = 296.0;
                }
            }
            const auto closedCompoundDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns);
            const bool deepPitSpilledIntoShallowPit = closedCompoundDrainage.catchmentAreaSquareMeters[shallowPitCell] >
                                                      closedCompoundDrainage.catchmentAreaSquareMeters[deepPitCell];

            // Now cool surrounding compound-basin rim/bowl slopes (leaving deepPitCell warm & arid at 294 K) and warm
            // the ocean so the merged compound basin overflows its outer rim saddle into the ocean -> evaporite == 0.0.
            auto overflowingCompoundPlanet = columns;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (cellIndex == deepPitCell) {
                    continue;
                }
                if (overflowingCompoundPlanet.waterMassKilograms[cellIndex] > 0.0) {
                    overflowingCompoundPlanet.surfaceTemperatureKelvin[cellIndex] = 310.0;
                } else {
                    overflowingCompoundPlanet.surfaceTemperatureKelvin[cellIndex] = 273.5;
                }
            }
            const auto overflowingCompoundDrainage =
                columnHydrosphere::evaluateColumnHydrologicDrainage(overflowingCompoundPlanet);
            if (currentTest.verbose) {
                std::printf("  [t1b-compound-basin] deepArea=%.2e shallowArea=%.2e spilled=%d closedPhi=%.2f "
                            "closedEvap=%.3f overflowPhi=%.2f overflowEvap=%.3f\n",
                            closedCompoundDrainage.catchmentAreaSquareMeters[deepPitCell],
                            closedCompoundDrainage.catchmentAreaSquareMeters[shallowPitCell],
                            static_cast<int>(deepPitSpilledIntoShallowPit),
                            closedCompoundDrainage.budykoAridityIndex[deepPitCell],
                            closedCompoundDrainage.closedBasinEvaporiteIndex[deepPitCell],
                            overflowingCompoundDrainage.budykoAridityIndex[deepPitCell],
                            overflowingCompoundDrainage.closedBasinEvaporiteIndex[deepPitCell]);
            }
            requireSimulationCondition(
                failures,
                internalSaddleCell < cellCount && shallowPitCell < cellCount && deepPitSpilledIntoShallowPit &&
                    closedCompoundDrainage.budykoAridityIndex[deepPitCell] > 2.0f &&
                    closedCompoundDrainage.closedBasinEvaporiteIndex[deepPitCell] > 0.5f &&
                    overflowingCompoundDrainage.closedBasinEvaporiteIndex[deepPitCell] == 0.0f,
                "Merged non-overflowing compound endorheic basin retains evaporite > 0.5 on its deepest (-600 m) floor "
                "after spilling into its shallower (-100 m) sub-pit, and drops to 0.0 once the outer rim overflows");
        }
    }

    // 19. Slice T1B cold wet vs cold dry vs warm wet terrestrial snow & glacier equilibrium.
    {
        auto cryospherePlanet = buildTemperateSolidPlanet(2U, true, false);
        if (cryospherePlanet) {
            auto& columns = *cryospherePlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            std::uint32_t coldWetLandCell = 0U;
            std::uint32_t warmWetLandCell = 0U;
            std::uint32_t oceanCell = 0U;
            bool foundColdLand = false;
            bool foundWarmLand = false;
            bool foundOcean = false;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double absoluteSineLatitude = std::abs(direction.coordinateY);
                if (direction.coordinateX > 0.15 && absoluteSineLatitude < 0.65) {
                    columns.elevationMeters[cellIndex] = -1500.0;
                    columns.waterMassKilograms[cellIndex] =
                        1500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                    columns.surfaceTemperatureKelvin[cellIndex] = 294.0;
                    if (!foundOcean) {
                        oceanCell = cellIndex;
                        foundOcean = true;
                    }
                } else {
                    columns.elevationMeters[cellIndex] = 1200.0;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                    if (absoluteSineLatitude > 0.65) {
                        columns.surfaceTemperatureKelvin[cellIndex] = 252.0;
                        if (!foundColdLand) {
                            coldWetLandCell = cellIndex;
                            foundColdLand = true;
                        }
                    } else {
                        columns.surfaceTemperatureKelvin[cellIndex] = 290.0;
                        if (!foundWarmLand) {
                            warmWetLandCell = cellIndex;
                            foundWarmLand = true;
                        }
                    }
                }
            }
            const auto wetDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns);

            auto coldDryPlanet = columns;
            std::fill(coldDryPlanet.waterMassKilograms.begin(), coldDryPlanet.waterMassKilograms.end(), 0.0);
            coldDryPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            coldDryPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            const auto coldDryDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(coldDryPlanet);

            bool warmAndDryStrictlyZero = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.surfaceTemperatureKelvin[cellIndex] > 276.0 &&
                    (wetDrainage.equilibriumSnowIceFraction[cellIndex] != 0.0f ||
                     wetDrainage.equilibriumGlacierFraction[cellIndex] != 0.0f)) {
                    warmAndDryStrictlyZero = false;
                }
                if (coldDryDrainage.equilibriumSnowIceFraction[cellIndex] != 0.0f ||
                    coldDryDrainage.equilibriumGlacierFraction[cellIndex] != 0.0f) {
                    warmAndDryStrictlyZero = false;
                }
            }
            float peakColdSnow = 0.0f;
            float peakColdGlacier = 0.0f;
            bool glacierBoundedBySnow = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.surfaceTemperatureKelvin[cellIndex] < 260.0) {
                    const float snow = wetDrainage.equilibriumSnowIceFraction[cellIndex];
                    const float glacier = wetDrainage.equilibriumGlacierFraction[cellIndex];
                    peakColdSnow = std::max(peakColdSnow, snow);
                    peakColdGlacier = std::max(peakColdGlacier, glacier);
                    if (glacier > snow) {
                        glacierBoundedBySnow = false;
                    }
                }
            }
            if (currentTest.verbose) {
                std::printf("  [t1b-cryosphere] coldCell=%u snow=%.3f glacier=%.3f | peakColdSnow=%.3f "
                            "peakColdGlacier=%.3f\n",
                            coldWetLandCell, wetDrainage.equilibriumSnowIceFraction[coldWetLandCell],
                            wetDrainage.equilibriumGlacierFraction[coldWetLandCell], peakColdSnow, peakColdGlacier);
            }
            requireSimulationCondition(
                failures,
                foundColdLand && foundWarmLand && foundOcean && peakColdSnow > 0.5f && peakColdGlacier > 0.2f &&
                    wetDrainage.equilibriumSnowIceFraction[coldWetLandCell] > 0.25f && glacierBoundedBySnow &&
                    wetDrainage.equilibriumSnowIceFraction[warmWetLandCell] == 0.0f &&
                    wetDrainage.equilibriumGlacierFraction[warmWetLandCell] == 0.0f &&
                    wetDrainage.equilibriumSnowIceFraction[oceanCell] == 0.0f &&
                    wetDrainage.equilibriumGlacierFraction[oceanCell] == 0.0f && warmAndDryStrictlyZero,
                "Terrestrial cryosphere equilibrium produces positive snow & glacier fractions strictly on cold wet "
                "subaerial land and exact 0.0 on warm land, oceans, and cold waterless planets");
        }
    }

    // 22. Shared precomputed TwoDimensionalSurfaceWindField overloads preserve exact bitwise identity with their
    //     elapsedSeconds convenience overloads (1T & 4T) and respond cleanly to early-epoch vs present-epoch time.
    {
        auto sharedWindPlanet = buildTemperateSolidPlanet(3U, true, false);
        requireSimulationCondition(failures, sharedWindPlanet.has_value(),
                                   "Shared-wind overload test planet initializes");
        if (sharedWindPlanet) {
            auto& columns = *sharedWindPlanet;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double sineLatitude = std::clamp(direction.coordinateY, -1.0, 1.0);
                columns.surfaceTemperatureKelvin[cellIndex] = 298.0 - 38.0 * sineLatitude * sineLatitude;
                const bool isContinent = direction.coordinateX > 0.15;
                if (isContinent) {
                    const double mountainRidge =
                        direction.coordinateX > 0.35 && direction.coordinateX < 0.65 ? 3200.0 : 400.0;
                    columns.elevationMeters[cellIndex] = mountainRidge;
                    columns.waterMassKilograms[cellIndex] = 0.0;
                } else {
                    columns.elevationMeters[cellIndex] = -2500.0;
                    columns.waterMassKilograms[cellIndex] =
                        2500.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
            }

            const double earlyEpochSeconds = 0.0;
            const double presentEpochSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
            core::WorkQueue workQueue(4U);

            const auto earlyWindField =
                columnClimate::evaluateTwoDimensionalSurfaceWind(columns, earlyEpochSeconds, &workQueue, false);
            const auto presentWindField =
                columnClimate::evaluateTwoDimensionalSurfaceWind(columns, presentEpochSeconds, &workQueue, false);

            const auto earlyDrainagePrecomputed =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, earlyWindField, &workQueue);
            const auto earlyDrainageConvenience =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, earlyEpochSeconds, &workQueue);
            const auto presentDrainagePrecomputed =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, presentWindField, &workQueue);
            const auto presentDrainageConvenience =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, presentEpochSeconds, &workQueue);
            const auto defaultDrainageConvenience =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, &workQueue);

            const auto bitwiseFloatVectorEqual = [](const std::vector<float>& first,
                                                    const std::vector<float>& second) noexcept -> bool {
                return first.size() == second.size() &&
                       (first.empty() || std::memcmp(first.data(), second.data(), first.size() * sizeof(float)) == 0);
            };
            const auto drainageSnapshotsBitwiseEqual =
                [&](const columnHydrosphere::ColumnHydrologicDrainageSnapshot& first,
                    const columnHydrosphere::ColumnHydrologicDrainageSnapshot& second) noexcept -> bool {
                return bitwiseFloatVectorEqual(first.grossPrecipitationMetersPerSecond,
                                               second.grossPrecipitationMetersPerSecond) &&
                       bitwiseFloatVectorEqual(first.potentialEvaporationMetersPerSecond,
                                               second.potentialEvaporationMetersPerSecond) &&
                       bitwiseFloatVectorEqual(first.netRunoffSurplusMetersPerSecond,
                                               second.netRunoffSurplusMetersPerSecond) &&
                       bitwiseFloatVectorEqual(first.budykoAridityIndex, second.budykoAridityIndex) &&
                       bitwiseFloatVectorEqual(first.catchmentAreaSquareMeters, second.catchmentAreaSquareMeters) &&
                       bitwiseFloatVectorEqual(first.runoffDischargeCubicMetersPerSecond,
                                               second.runoffDischargeCubicMetersPerSecond) &&
                       bitwiseFloatVectorEqual(first.downhillFlowEast, second.downhillFlowEast) &&
                       bitwiseFloatVectorEqual(first.downhillFlowNorth, second.downhillFlowNorth) &&
                       bitwiseFloatVectorEqual(first.closedBasinEvaporiteIndex, second.closedBasinEvaporiteIndex) &&
                       bitwiseFloatVectorEqual(first.equilibriumSnowIceFraction, second.equilibriumSnowIceFraction) &&
                       bitwiseFloatVectorEqual(first.equilibriumGlacierFraction, second.equilibriumGlacierFraction);
            };

            double maximumEarlyVersusPresentPrecipitationDifference = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                maximumEarlyVersusPresentPrecipitationDifference = std::max(
                    maximumEarlyVersusPresentPrecipitationDifference,
                    std::abs(
                        static_cast<double>(earlyDrainageConvenience.grossPrecipitationMetersPerSecond[cellIndex]) -
                        static_cast<double>(presentDrainageConvenience.grossPrecipitationMetersPerSecond[cellIndex])));
            }

            const auto oceanWavesPrecomputed =
                columnHydrosphere::evaluatePlanetaryOceanWindAndFetch(columns, earlyWindField, &workQueue);
            const auto oceanWavesConvenience =
                columnHydrosphere::evaluatePlanetaryOceanWindAndFetch(columns, earlyEpochSeconds, &workQueue);
            const bool oceanWavesBitwiseEqual =
                oceanWavesPrecomputed.hasAnyWindWaves == oceanWavesConvenience.hasAnyWindWaves &&
                oceanWavesPrecomputed.columnSamples.size() == oceanWavesConvenience.columnSamples.size() &&
                std::memcmp(oceanWavesPrecomputed.columnSamples.data(), oceanWavesConvenience.columnSamples.data(),
                            oceanWavesPrecomputed.columnSamples.size() *
                                sizeof(columnHydrosphere::ColumnOceanWindWaveSample)) == 0 &&
                std::bit_cast<std::uint64_t>(oceanWavesPrecomputed.airDensityKilogramsPerCubicMeter) ==
                    std::bit_cast<std::uint64_t>(oceanWavesConvenience.airDensityKilogramsPerCubicMeter) &&
                std::bit_cast<std::uint64_t>(oceanWavesPrecomputed.airToWaterDensityRatio) ==
                    std::bit_cast<std::uint64_t>(oceanWavesConvenience.airToWaterDensityRatio);

            const auto surfaceWindPrecomputedSerial =
                columnHydrosphere::evaluatePlanetarySurfaceWindField(columns, earlyWindField);
            const auto surfaceWindPrecomputedParallel =
                columnHydrosphere::evaluatePlanetarySurfaceWindField(columns, earlyWindField, &workQueue);
            const auto surfaceWindConvenience =
                columnHydrosphere::evaluatePlanetarySurfaceWindField(columns, earlyEpochSeconds, &workQueue);
            const bool surfaceWindBitwiseEqual =
                bitwiseFloatVectorEqual(surfaceWindPrecomputedSerial.windEastMetersPerSecond,
                                        surfaceWindConvenience.windEastMetersPerSecond) &&
                bitwiseFloatVectorEqual(surfaceWindPrecomputedSerial.windNorthMetersPerSecond,
                                        surfaceWindConvenience.windNorthMetersPerSecond) &&
                bitwiseFloatVectorEqual(surfaceWindPrecomputedSerial.windSpeedTenMetersPerSecond,
                                        surfaceWindConvenience.windSpeedTenMetersPerSecond) &&
                bitwiseFloatVectorEqual(surfaceWindPrecomputedParallel.windEastMetersPerSecond,
                                        surfaceWindConvenience.windEastMetersPerSecond) &&
                bitwiseFloatVectorEqual(surfaceWindPrecomputedParallel.windNorthMetersPerSecond,
                                        surfaceWindConvenience.windNorthMetersPerSecond) &&
                bitwiseFloatVectorEqual(surfaceWindPrecomputedParallel.windSpeedTenMetersPerSecond,
                                        surfaceWindConvenience.windSpeedTenMetersPerSecond) &&
                std::bit_cast<std::uint64_t>(surfaceWindPrecomputedSerial.referenceOceanWindSpeedMetersPerSecond) ==
                    std::bit_cast<std::uint64_t>(surfaceWindConvenience.referenceOceanWindSpeedMetersPerSecond);

            requireSimulationCondition(
                failures,
                drainageSnapshotsBitwiseEqual(earlyDrainagePrecomputed, earlyDrainageConvenience) &&
                    drainageSnapshotsBitwiseEqual(presentDrainagePrecomputed, presentDrainageConvenience) &&
                    drainageSnapshotsBitwiseEqual(presentDrainageConvenience, defaultDrainageConvenience) &&
                    earlyWindField.referenceOceanWindSpeedMetersPerSecond <
                        presentWindField.referenceOceanWindSpeedMetersPerSecond &&
                    maximumEarlyVersusPresentPrecipitationDifference > 1.0e-11 && oceanWavesBitwiseEqual &&
                    oceanWavesPrecomputed.hasAnyWindWaves && surfaceWindBitwiseEqual,
                "Precomputed TwoDimensionalSurfaceWindField overloads for hydrologic drainage, ocean wind/fetch, and "
                "surface wind match elapsedSeconds convenience overloads bit-for-bit and respond to early versus "
                "present epoch");

            // Guard checks: vacuum planet and mismatched wind grids must yield zero wind vectors & metadata on
            // evaluatePlanetarySurfaceWindField and fall back to empty wind cleanly in
            // evaluateColumnHydrologicDrainage.
            auto vacuumColumns = columns;
            vacuumColumns.parameters.enableAtmosphere = false;
            const auto vacuumSurfaceWind =
                columnHydrosphere::evaluatePlanetarySurfaceWindField(vacuumColumns, presentWindField, &workQueue);
            auto mismatchedWindField = presentWindField;
            mismatchedWindField.windNorthMetersPerSecond.pop_back();
            for (double& speed : mismatchedWindField.windSpeedTenMetersPerSecond) {
                speed *= 5.0;
            }
            const auto mismatchedSurfaceWind =
                columnHydrosphere::evaluatePlanetarySurfaceWindField(columns, mismatchedWindField, &workQueue);
            const auto isZeroWindField = [cellCount](const columnHydrosphere::PlanetarySurfaceWindField& field) {
                const auto allZero = [](const std::vector<float>& values) {
                    return std::ranges::all_of(values, [](float value) noexcept {
                        return value == 0.0F;
                    });
                };
                return field.windEastMetersPerSecond.size() == cellCount &&
                       field.windNorthMetersPerSecond.size() == cellCount &&
                       field.windSpeedTenMetersPerSecond.size() == cellCount &&
                       field.meanSurfaceTemperatureKelvin == 0.0 &&
                       field.referenceLandWindSpeedMetersPerSecond == 0.0 &&
                       field.referenceOceanWindSpeedMetersPerSecond == 0.0 && allZero(field.windEastMetersPerSecond) &&
                       allZero(field.windNorthMetersPerSecond) && allZero(field.windSpeedTenMetersPerSecond);
            };
            const auto mismatchedDrainage =
                columnHydrosphere::evaluateColumnHydrologicDrainage(columns, mismatchedWindField, &workQueue);
            const auto emptyWindDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(
                columns, columnClimate::TwoDimensionalSurfaceWindField{}, &workQueue);
            requireSimulationCondition(
                failures,
                isZeroWindField(vacuumSurfaceWind) && isZeroWindField(mismatchedSurfaceWind) &&
                    drainageSnapshotsBitwiseEqual(mismatchedDrainage, emptyWindDrainage),
                "Precomputed surface wind and hydrologic drainage guard vacuum planets and mismatched wind grids");
        }
    }

    // 23. Evaporative moisture-source flux is strictly continuous at columnWaterMass -> 0+ (bounded by 9-day Trenberth
    //     1998 available water supply) and duration-invariant for deep oceans across 1 day and 1 Myr.
    {
        auto moistureContinuityPlanet = buildTemperateSolidPlanet(2U, true, true);
        requireSimulationCondition(failures, moistureContinuityPlanet.has_value(),
                                   "Evaporative continuity test planet initializes");
        if (moistureContinuityPlanet) {
            const auto& baseColumns = *moistureContinuityPlanet;
            const auto& grid = *baseColumns.grid;
            const std::uint32_t cellCount = baseColumns.columnCount();
            constexpr std::array<double, 5U> sweepDepthsMeters{0.0, 1.0e-6, 1.0e-3, 1.0, 4'000.0};
            constexpr double oneDaySeconds = chronology::secondsPerJulianDay;
            constexpr double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;

            const auto sampleEvaporativeClimateAtDepthAndDuration = [&](double workingDepthMeters,
                                                                        double stepDurationSeconds) {
                auto columns = baseColumns;
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    columns.waterMassKilograms[cellIndex] =
                        workingDepthMeters * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
                }
                std::vector<double> routedWaterMass;
                std::vector<std::uint8_t> subBoilingMask;
                columnHydrosphere::HydrosphereErosionClimateContext erosionClimate{};
                static_cast<void>(columnHydrosphere::evaluateHydrologicClimateForcing(
                    columns, columns.elevationMeters, 0.0, stepDurationSeconds, true, routedWaterMass, subBoilingMask,
                    nullptr, &erosionClimate));
                const double grossPrecipitationRate =
                    (erosionClimate.valid && !erosionClimate.grossPrecipitationMetersPerSecond.empty())
                        ? erosionClimate.grossPrecipitationMetersPerSecond[0U]
                        : 0.0;
                const double precipitableWaterMassPerSquareMeter =
                    !columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.empty()
                        ? static_cast<double>(columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[0U])
                        : 0.0;
                return std::pair<double, double>{grossPrecipitationRate, precipitableWaterMassPerSquareMeter};
            };

            std::array<double, 5U> oneDayPrecipitation{};
            std::array<double, 5U> oneMillionYearPrecipitation{};
            std::array<double, 5U> oneDayPrecipitableWater{};
            std::array<double, 5U> oneMillionYearPrecipitableWater{};
            for (std::size_t depthIndex = 0U; depthIndex < sweepDepthsMeters.size(); ++depthIndex) {
                const auto oneDaySample =
                    sampleEvaporativeClimateAtDepthAndDuration(sweepDepthsMeters[depthIndex], oneDaySeconds);
                const auto oneMillionYearSample =
                    sampleEvaporativeClimateAtDepthAndDuration(sweepDepthsMeters[depthIndex], oneMillionYearsSeconds);
                oneDayPrecipitation[depthIndex] = oneDaySample.first;
                oneDayPrecipitableWater[depthIndex] = oneDaySample.second;
                oneMillionYearPrecipitation[depthIndex] = oneMillionYearSample.first;
                oneMillionYearPrecipitableWater[depthIndex] = oneMillionYearSample.second;
            }

            const double oceanPrecipitationDay = oneDayPrecipitation[4U];
            const double oceanPrecipitableWaterDay = oneDayPrecipitableWater[4U];
            requireSimulationCondition(
                failures,
                oneDayPrecipitation[0U] == 0.0 && oneMillionYearPrecipitation[0U] == 0.0 &&
                    oneDayPrecipitableWater[0U] == 0.0 && oneMillionYearPrecipitableWater[0U] == 0.0 &&
                    oneDayPrecipitation[1U] > 0.0 && oneDayPrecipitation[1U] < 1.0e-3 * oceanPrecipitationDay &&
                    oneMillionYearPrecipitation[1U] > 0.0 &&
                    oneMillionYearPrecipitation[1U] < 1.0e-3 * oceanPrecipitationDay &&
                    oneDayPrecipitableWater[1U] > 0.0 &&
                    oneDayPrecipitableWater[1U] < 1.0e-3 * oceanPrecipitableWaterDay &&
                    oneDayPrecipitation[2U] > oneDayPrecipitation[1U] &&
                    oneDayPrecipitation[2U] < oceanPrecipitationDay &&
                    oneDayPrecipitableWater[2U] > oneDayPrecipitableWater[1U] &&
                    oneDayPrecipitableWater[2U] < oceanPrecipitableWaterDay && oceanPrecipitationDay > 0.0 &&
                    oceanPrecipitableWaterDay > 0.0 &&
                    bitwiseDoubleEqual(oneDayPrecipitation[3U], oceanPrecipitationDay) &&
                    bitwiseDoubleEqual(oneMillionYearPrecipitation[3U], oceanPrecipitationDay) &&
                    bitwiseDoubleEqual(oneMillionYearPrecipitation[4U], oceanPrecipitationDay) &&
                    bitwiseDoubleEqual(oneDayPrecipitableWater[3U], oceanPrecipitableWaterDay) &&
                    bitwiseDoubleEqual(oneMillionYearPrecipitableWater[3U], oceanPrecipitableWaterDay) &&
                    bitwiseDoubleEqual(oneMillionYearPrecipitableWater[4U], oceanPrecipitableWaterDay),
                "Evaporative moisture flux is strictly continuous at 0+ (trace 1e-6 m film < 1e-3 * ocean flux, 0.0 "
                "m == 0.0) and duration-invariant for 1.0 m and 4,000 m oceans across 1 day and 1 Myr");
        }
    }

    // 24. Maykut & Untersteiner (1971) / Warren et al. (1999) / Kwok et al. (2004) snow-insulated polar sea-ice
    //     equilibrium stays within multi-year Arctic thickness bounds (~2-6 m) on temperate oceans while preserving
    //     kilometer-scale geothermal-flux-limited sea ice in ice-locked Snowball Earth (circulation == 0).
    {
        constexpr double unitArea = 1.0e10;
        constexpr double deepOceanWaterMass = 3'000.0 * unitArea * waterDensity;
        const auto centralArctic = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 255.0, 0.06, 1.0, 2.0);
        const auto severePolar = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 225.0, 0.06, 1.0, 2.0);
        const auto snowballEarth = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 225.0, 0.06, 0.0, 2.0);
        const double centralArcticThickness =
            centralArctic.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                              std::max(centralArctic.iceFraction, 1.0e-12));
        const double severePolarThickness =
            severePolar.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                            std::max(severePolar.iceFraction, 1.0e-12));
        const double snowballThickness =
            snowballEarth.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                              std::max(snowballEarth.iceFraction, 1.0e-12));
        requireSimulationCondition(
            failures,
            centralArcticThickness >= 1.5 && centralArcticThickness <= 4.0 && severePolarThickness >= 2.0 &&
                severePolarThickness <= 6.5 && severePolarThickness > centralArcticThickness &&
                snowballThickness > 500.0,
            "Snow-insulated Maykut-Untersteiner / Kwok polar sea ice equilibrates at ~2-6 m on temperate oceans "
            "while Snowball Earth (circulation == 0) still grows > 500 m geothermal sea ice");
    }

    // 25. Hydrologic boiling mask gates crustal melt strictly on surface accessibility: deep Moho melt (phi = 0.55)
    //     beneath a cool 270 K, 80 km continent stays sub-boiling and retains grounded ice, whereas an exposed 1.5 km
    //     molten lid flashes to boiling.
    {
        auto boilingGatePlanet = buildTemperateSolidPlanet(2U, true, true);
        if (boilingGatePlanet) {
            auto& columns = *boilingGatePlanet;
            const auto& grid = *columns.grid;
            columns.surfaceTemperatureKelvin[0U] = 270.0;
            columns.lithosphereThicknessMeters[0U] = 80'000.0;
            columns.surfaceLiquidFraction[0U] = 0.55;
            columns.waterMassKilograms[0U] = 0.0;
            columns.surfaceIceMassKilograms[0U] = 500.0 * grid.cellAreasSquareMeters[0U] * waterDensity;
            columns.surfaceIceFraction[0U] = 1.0;

            columns.surfaceTemperatureKelvin[1U] = 270.0;
            columns.lithosphereThicknessMeters[1U] = 1'500.0;
            columns.surfaceLiquidFraction[1U] = 0.55;
            columns.waterMassKilograms[1U] = 0.0;
            columns.surfaceIceMassKilograms[1U] = 500.0 * grid.cellAreasSquareMeters[1U] * waterDensity;
            columns.surfaceIceFraction[1U] = 1.0;

            const bool thickLidMolten = columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, 0U);
            const bool thinLidMolten = columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, 1U);
            const double thickIceBefore = columns.surfaceIceMassKilograms[0U];
            std::vector<double> routedWater;
            std::vector<std::uint8_t> subBoilingMask;
            const auto boilingEvaluation =
                columnHydrosphere::detail::evaluateHydrologicBoilingMask(columns, routedWater, subBoilingMask, nullptr);
            requireSimulationCondition(
                failures,
                !thickLidMolten && thinLidMolten && boilingEvaluation.hasSubBoilingSurface &&
                    subBoilingMask[0U] == 1U && subBoilingMask[1U] == 0U &&
                    columns.surfaceIceMassKilograms[0U] == thickIceBefore && columns.surfaceIceMassKilograms[1U] == 0.0,
                "Hydrologic boiling mask preserves grounded ice on cool 80 km lithosphere with deep Moho melt while "
                "flashing exposed 1.5 km molten lid");
        }
    }

    return failures;
}

int runColumnHydrosphereIntegrationTests() {
    int failures = 0;

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.initialPotentialTemperatureKelvin = 1600.0;
    parameters.enableAtmosphere = true;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "Wet L3 Earth integration planet initializes");
    if (!initialized) {
        return failures;
    }

    auto stateSingle = *initialized;
    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{stepIndex * oneMillionYearsSeconds},
            .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
        };
        auto stepped = planetEvolution::advancePlanetColumns(stateSingle, interval);
        requireSimulationCondition(failures, stepped.has_value(), "Wet L3 Earth coupled evolution step succeeds");
        if (!stepped) {
            return failures;
        }
        stateSingle = std::move(stepped->columns);
    }

    const auto balance = planetColumns::computePlanetColumnBalance(stateSingle);
    const double totalSpatialWater = balance.waterMassKilograms;
    auto nextSingle = planetEvolution::advancePlanetColumns(
        stateSingle, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{4 * oneMillionYearsSeconds},
                                            .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
    core::WorkQueue workQueue(4U);
    planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue};
    auto nextMulti = planetEvolution::advancePlanetColumns(
        stateSingle,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{4 * oneMillionYearsSeconds},
                               .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}},
        multiInputs);

    if (currentTest.verbose && nextSingle) {
        std::printf("  [wet-L3-5Myr] spatialOcean=%.2f EarthOceans buffer=%.2e kg wetFrac=%.2f basins=%u "
                    "maxDepth=%.0f m drySubZero=%u\n",
                    nextSingle->balance.waterMassKilograms / columnAtmosphere::earthReferenceOceanMassKilograms,
                    nextSingle->columns.atmosphere.condensedSurfaceWaterMassKilograms,
                    nextSingle->hydrosphere.wetSurfaceAreaFraction, nextSingle->hydrosphere.activeWetBasinCount,
                    nextSingle->hydrosphere.maximumWaterDepthMeters, nextSingle->hydrosphere.drySubZeroColumnCount);
    }

    double maximumComponentSurfaceSpreadMeters = 0.0;
    if (nextSingle) {
        const auto& evolvedColumns = nextSingle->columns;
        const auto& grid = *evolvedColumns.grid;
        const std::uint32_t cellCount = evolvedColumns.columnCount();
        std::vector<std::uint8_t> visited(cellCount, 0U);
        std::vector<std::uint32_t> stack;
        for (std::uint32_t startCell = 0U; startCell < cellCount; ++startCell) {
            if (visited[startCell] != 0U || !(evolvedColumns.waterMassKilograms[startCell] > 0.0)) {
                continue;
            }
            double minimumSurface = std::numeric_limits<double>::infinity();
            double maximumSurface = -std::numeric_limits<double>::infinity();
            visited[startCell] = 1U;
            stack.push_back(startCell);
            while (!stack.empty()) {
                const std::uint32_t cellIndex = stack.back();
                stack.pop_back();
                const double depthMeters = evolvedColumns.waterMassKilograms[cellIndex] /
                                           (grid.cellAreasSquareMeters[cellIndex] * waterDensity);
                const double surfaceElevation = evolvedColumns.elevationMeters[cellIndex] + depthMeters;
                minimumSurface = std::min(minimumSurface, surfaceElevation);
                maximumSurface = std::max(maximumSurface, surfaceElevation);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                    if (neighborIndex < cellCount && visited[neighborIndex] == 0U &&
                        evolvedColumns.waterMassKilograms[neighborIndex] > 0.0) {
                        visited[neighborIndex] = 1U;
                        stack.push_back(neighborIndex);
                    }
                }
            }
            maximumComponentSurfaceSpreadMeters =
                std::max(maximumComponentSurfaceSpreadMeters, maximumSurface - minimumSurface);
        }
    }

    requireSimulationCondition(
        failures,
        totalSpatialWater > 0.5e21 && nextSingle.has_value() && nextMulti.has_value() &&
            nextSingle->columns.atmosphere.condensedSurfaceWaterMassKilograms == 0.0 &&
            nextSingle->balance.waterMassKilograms > 0.5e21 && maximumComponentSurfaceSpreadMeters < 1.0e-5 &&
            bitwiseColumnsWaterAndElevationEqual(nextSingle->columns, nextMulti->columns),
        "Full coupled wet L3 Earth evolution condenses ocean into spatial columns with zero unrouted buffer, "
        "machine-precision equipotential wet surfaces over flexural relief, and bitwise 1T == 4T parity");
    // 24. Maykut & Untersteiner (1971) / Warren et al. (1999) / Kwok et al. (2004) snow-insulated polar sea-ice
    //     equilibrium stays within multi-year Arctic thickness bounds (~2-6 m) on temperate oceans while preserving
    //     kilometer-scale geothermal-flux-limited sea ice in ice-locked Snowball Earth (circulation == 0).
    {
        constexpr double unitArea = 1.0e10;
        constexpr double deepOceanWaterMass = 3'000.0 * unitArea * waterDensity;
        const auto centralArctic = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 255.0, 0.06, 1.0, 2.0);
        const auto severePolar = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 225.0, 0.06, 1.0, 2.0);
        const auto snowballEarth = columnHydrosphere::detail::evaluateColumnSeaIceAtTemperature(
            deepOceanWaterMass, unitArea, false, 225.0, 0.06, 0.0, 2.0);
        const double centralArcticThickness =
            centralArctic.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                              std::max(centralArctic.iceFraction, 1.0e-12));
        const double severePolarThickness =
            severePolar.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                            std::max(severePolar.iceFraction, 1.0e-12));
        const double snowballThickness =
            snowballEarth.iceMassKilograms / (unitArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter *
                                              std::max(snowballEarth.iceFraction, 1.0e-12));
        requireSimulationCondition(
            failures,
            centralArcticThickness >= 1.5 && centralArcticThickness <= 4.0 && severePolarThickness >= 2.0 &&
                severePolarThickness <= 6.5 && severePolarThickness > centralArcticThickness &&
                snowballThickness > 500.0,
            "Snow-insulated Maykut-Untersteiner / Kwok polar sea ice equilibrates at ~2-6 m on temperate oceans "
            "while Snowball Earth (circulation == 0) still grows > 500 m geothermal sea ice");
    }

    // 25. Hydrologic boiling mask gates crustal melt strictly on surface accessibility: deep Moho melt (phi = 0.55)
    //     beneath a cool 270 K, 80 km continent stays sub-boiling and retains grounded ice, whereas an exposed 1.5 km
    //     molten lid flashes to boiling.
    {
        auto boilingGatePlanet = buildTemperateSolidPlanet(2U, true, true);
        if (boilingGatePlanet) {
            auto& columns = *boilingGatePlanet;
            const auto& grid = *columns.grid;
            columns.surfaceTemperatureKelvin[0U] = 270.0;
            columns.lithosphereThicknessMeters[0U] = 80'000.0;
            columns.surfaceLiquidFraction[0U] = 0.55;
            columns.waterMassKilograms[0U] = 0.0;
            columns.surfaceIceMassKilograms[0U] = 500.0 * grid.cellAreasSquareMeters[0U] * waterDensity;
            columns.surfaceIceFraction[0U] = 1.0;

            columns.surfaceTemperatureKelvin[1U] = 270.0;
            columns.lithosphereThicknessMeters[1U] = 1'500.0;
            columns.surfaceLiquidFraction[1U] = 0.55;
            columns.waterMassKilograms[1U] = 0.0;
            columns.surfaceIceMassKilograms[1U] = 500.0 * grid.cellAreasSquareMeters[1U] * waterDensity;
            columns.surfaceIceFraction[1U] = 1.0;

            const bool thickLidMolten = columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, 0U);
            const bool thinLidMolten = columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, 1U);
            const double thickIceBefore = columns.surfaceIceMassKilograms[0U];
            std::vector<double> routedWater;
            std::vector<std::uint8_t> subBoilingMask;
            const auto boilingEvaluation =
                columnHydrosphere::detail::evaluateHydrologicBoilingMask(columns, routedWater, subBoilingMask, nullptr);
            requireSimulationCondition(
                failures,
                !thickLidMolten && thinLidMolten && boilingEvaluation.hasSubBoilingSurface &&
                    subBoilingMask[0U] == 1U && subBoilingMask[1U] == 0U &&
                    columns.surfaceIceMassKilograms[0U] == thickIceBefore && columns.surfaceIceMassKilograms[1U] == 0.0,
                "Hydrologic boiling mask preserves grounded ice on cool 80 km lithosphere with deep Moho melt while "
                "flashing exposed 1.5 km molten lid");
        }
    }

    return failures;
}

} // namespace derivean::simulation::test
