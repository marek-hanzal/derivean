#include "RockCycleTestHelpers.hpp"
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkCoupledAllProcessConservationAndBitwiseParity(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(4U, 282.0, true);
    requireSimulationCondition(failures, built.has_value(), "Coupled rock-cycle parity planet initializes");
    if (!built) {
        return;
    }
    auto initialColumns = std::move(*built);
    const auto& grid = *initialColumns.grid;
    const std::uint32_t cellCount = initialColumns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Sculpt a hemisphere continent with polar glaciated highlands, equatorial shelf, volcanic edifices, sediments,
    // evaporites, and warm ocean so fluvial + glacial + coastal + aeolian + tectonics + carbonate all run together.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const bool isContinent = direction.coordinateX > 0.20;
        if (isContinent) {
            const double mountainHeightFactor = std::clamp((direction.coordinateX - 0.20) / 0.80, 0.0, 1.0);
            const double felsicThickness = 18'000.0 + 20'000.0 * mountainHeightFactor;
            const double temperature = direction.coordinateY > 0.45 ? 263.0 : 288.0;
            rockCycle::configureColumnCrustAndThermalState(initialColumns, cellIndex, 7'000.0, felsicThickness, 450.0,
                                                           temperature);
            initialColumns.coarseSiliciclasticMassKilograms[cellIndex] =
                800.0 * area * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
            initialColumns.fineSiliciclasticMassKilograms[cellIndex] =
                600.0 * area * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
            initialColumns.sedimentLithificationFraction[cellIndex] = 0.55;
            initialColumns.maficVolcanicEdificeThicknessMeters[cellIndex] = 1'200.0 * mountainHeightFactor;
            initialColumns.felsicVolcanicEdificeThicknessMeters[cellIndex] = 900.0 * mountainHeightFactor;
            initialColumns.evaporiteThicknessMeters[cellIndex] = direction.coordinateY < -0.20 ? 35.0 : 0.0;
            initialColumns.brittleDamage[cellIndex] = 0.35;
        } else {
            const double shelfDepth = direction.coordinateX > 0.05 ? 120.0 : 2'600.0;
            const double temperature = direction.coordinateY > 0.45 ? 272.0 : 290.0;
            rockCycle::configureColumnCrustAndThermalState(
                initialColumns, cellIndex, 7'000.0, direction.coordinateX > 0.05 ? 8'000.0 : 0.0, 420.0, temperature);
            initialColumns.waterMassKilograms[cellIndex] = shelfDepth * area * waterDensity;
        }
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(initialColumns);
    initialColumns.parameters.presentSolarConstantWattsPerSquareMeter = 1'680.0;
    initialColumns.parameters.enableBolideBombardment = true;
    initialColumns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 4.0e19;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(initialColumns, 4.0e19, 0.0, 0.0);
    planetColumns::computeColumnIsostasy(initialColumns);

    const time::PhysicalInterval coupledInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4000.0e6 * chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs singleInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
    const planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};

    auto singleStep = planetEvolution::advancePlanetColumns(initialColumns, coupledInterval, singleInputs);
    auto multiStep = planetEvolution::advancePlanetColumns(initialColumns, coupledInterval, multiInputs);
    if (currentTest.verbose && (!singleStep || !multiStep)) {
        std::printf("  [RockCycle coupled error] single='%s' multi='%s'\n",
                    singleStep ? "ok" : singleStep.error().c_str(), multiStep ? "ok" : multiStep.error().c_str());
    }
    requireSimulationCondition(failures, singleStep.has_value() && multiStep.has_value(),
                               "Coupled rock-cycle advancePlanetColumns succeeds on 1T and 4T with exact balance");
    if (!singleStep || !multiStep) {
        return;
    }

    const auto& columns = singleStep->columns;
    const double spatialCarbonateSum =
        rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double atmosphereCarbonate = columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    const double spatialCarbonateRelativeError =
        std::abs(spatialCarbonateSum - atmosphereCarbonate) / std::max(atmosphereCarbonate, 1.0);

    bool allSubPartitionBoundsValid = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double silicate = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
        const double siliciclastic =
            columns.coarseSiliciclasticMassKilograms[cellIndex] + columns.fineSiliciclasticMassKilograms[cellIndex];
        if (siliciclastic > silicate + 1.0e-9 * std::max(silicate, 1.0)) {
            allSubPartitionBoundsValid = false;
            break;
        }
    }
    if (currentTest.verbose) {
        std::printf(
            "  [Coupled Parity] carbonateError=%.2e bounds=%d fluvial=%.3e glacial=%.3e coastal=%.3e parity=%d\n",
            spatialCarbonateRelativeError, allSubPartitionBoundsValid ? 1 : 0,
            singleStep->erosion.fluvialTransportedCrustMassKilograms,
            singleStep->erosion.glacialTransportedCrustMassKilograms,
            singleStep->erosion.coastalTransportedCrustMassKilograms,
            rockCycle::bitwiseRockCycleArraysEqual(singleStep->columns, multiStep->columns) ? 1 : 0);
    }
    requireSimulationCondition(failures,
                               spatialCarbonateRelativeError < 1.0e-13 && allSubPartitionBoundsValid &&
                                   singleStep->erosion.fluvialTransportedCrustMassKilograms > 0.0 &&
                                   singleStep->erosion.glacialTransportedCrustMassKilograms > 0.0 &&
                                   singleStep->erosion.coastalTransportedCrustMassKilograms > 0.0 &&
                                   rockCycle::bitwiseRockCycleArraysEqual(singleStep->columns, multiStep->columns),
                               "Coupled all-process step activates fluvial+glacial+coastal with < 1e-13 carbonate "
                               "closure and 1T == 4T parity");
}

void checkCarbonateConservationAcrossAdvectionSubductionAndImpacts(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "Carbonate conservation test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double initialCarbonate = 8.0e19;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = initialCarbonate;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, initialCarbonate, 0.0, 0.0);

    // 1. Crustal tectonic advection & differentiation preserve sum(crustCarbonateCO2) to < 1e-14.
    std::vector<double> edgeNormalVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        edgeNormalVelocities[edgeIndex] = ((edgeIndex % 2U == 0U) ? 0.05 : -0.04) / chronology::secondsPerJulianYear;
    }
    columnTectonics::ColumnTectonicsStepSummary tectonicsSummary{};
    columnTectonics::advectAndDifferentiateCrustalColumns(
        columns, edgeNormalVelocities, 4.0e6 * chronology::secondsPerJulianYear, 4U, tectonicsSummary);
    const double postAdvectionSum = rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double advectionDrift = std::abs(postAdvectionSum - initialCarbonate) / initialCarbonate;
    requireSimulationCondition(failures, advectionDrift < 1.0e-14,
                               "Tectonic plate advection and differentiation conserve spatial carbonate to < 1e-14");

    // 2. Resolved giant impact crater excavation preserves sum(crustCarbonateCO2) to < 1e-14.
    const double characteristicSpacing = std::sqrt(grid.cellAreasSquareMeters[0U]);
    const double basinDiameter = 3.5 * characteristicSpacing;
    const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
        basinDiameter, columns.parameters.surfaceGravityMetersPerSecondSquared);
    const auto& direction = grid.cellDirections[0U];
    crustalImpacts::ImpactCraterRecord basinCrater{
        .centerDirectionX = static_cast<float>(direction.coordinateX),
        .centerDirectionY = static_cast<float>(direction.coordinateY),
        .centerDirectionZ = static_cast<float>(direction.coordinateZ),
        .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
        .hostCellIndex = 0U,
    };
    crustalImpacts::BolideImpactSurfaceResponse response{};
    response.lithosphericPenetrationRatio = 0.8;
    columnImpacts::ProjectileMaterialComposition projectile{};
    projectile.silicateMassFraction = 1.0;
    columnImpacts::ColumnImpactApplicationWorkspace impactWorkspace{};
    columnImpacts::ColumnImpactStepSummary impactSummary{};
    double meltWeightSum = 0.0;
    double accretionWeightSum = 0.0;
    const bool excavated = columnImpacts::excavateResolvedColumnImpactBasin(
        columns, 0U, basinCrater, response, projectile, 1.0e15, 1.0e21,
        columns.parameters.surfaceGravityMetersPerSecondSquared, characteristicSpacing, impactWorkspace, impactSummary,
        meltWeightSum, accretionWeightSum);
    const double postImpactSum = rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double impactDrift = std::abs(postImpactSum - initialCarbonate) / initialCarbonate;
    requireSimulationCondition(failures, excavated && impactDrift < 1.0e-14,
                               "Resolved impact crater excavation conserves spatial carbonate mass to < 1e-14");

    // 3. Subduction & thermal decarbonation withdraw proportionally while maintaining exact spatial closure.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = (cellIndex < cellCount / 2U) ? 1150.0 : 1020.0;
    }
    columnAtmosphere::VolcanicAtmosphereForcing subductionForcing{};
    subductionForcing.subductedBasaltRecycledKilograms = 1.0e18;
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e5 * chronology::secondsPerJulianYear)},
    };
    auto atmosphereStep =
        columnAtmosphere::evolveColumnAtmosphere(columns, interval, subductionForcing, {}, nullptr, true);
    const double postDecarbonationSum =
        rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double targetAfterDecarbonation = columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    const double decarbonationDrift =
        std::abs(postDecarbonationSum - targetAfterDecarbonation) / std::max(targetAfterDecarbonation, 1.0);
    requireSimulationCondition(
        failures,
        atmosphereStep.has_value() && atmosphereStep->thermallyDecarbonatedMassKilograms > 0.0 &&
            atmosphereStep->subductedCarbonateRecycledMassKilograms > 0.0 && decarbonationDrift < 1.0e-13,
        "Subduction and thermal decarbonation preserve exact spatial carbonate closure (< 1e-13)");
}

} // namespace

int runRockCycleAndGlacialIntegrationTests() {
    int failures = 0;
    checkCoupledAllProcessConservationAndBitwiseParity(failures);
    checkCarbonateConservationAcrossAdvectionSubductionAndImpacts(failures);
    return failures;
}

} // namespace derivean::simulation::test
