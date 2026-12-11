#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"
#include "planetary-isostasy/fn/EvaluateColumnIsostasy.hpp"
#include "planetary-isostasy/fn/SummarizePlanetaryIsostasy.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {
namespace {

void verifyAiryPrattDynamicAndTrenchUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double gravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared;
    constexpr double mantleDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansivity = secularThermal::mantleThermalExpansivityPerKelvin;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;

    // 1. Exact Airy compositional balance for shallow basalt, 35 km craton, AND deep metamorphic compaction (>0.70 GPa
    //    garnet-granulite/eclogite basalt + >1.60 GPa densified lower felsic crust).
    secularThermal::SecularThermalCellState isothermalMantle{};
    isothermalMantle.mantlePotentialTemperatureKelvin = 1'600.0;
    isothermalMantle.surfaceTemperatureKelvin = 1'600.0;
    isothermalMantle.thermalLithosphereThicknessMeters = 0.0;
    isothermalMantle.mantleMeltFraction = 0.0;

    CrustCellState ridgeBasalt{};
    ridgeBasalt.oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    ridgeBasalt.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(ridgeBasalt);
    const auto ridgeIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, ridgeBasalt, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double expectedRidgeAiry = 7'000.0 * (1.0 - oceanicBasaltDensityKilogramsPerCubicMeter / mantleDensity);

    CrustCellState continentalCraton{};
    continentalCraton.continentalFelsicMassPerSquareMeter = 35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    continentalCraton.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(continentalCraton);
    const auto cratonIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, continentalCraton, 1'600.0,
                                                                  gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double expectedCratonAiry = 35'000.0 * (1.0 - continentalFelsicDensityKilogramsPerCubicMeter / mantleDensity);

    CrustCellState deepMetamorphicColumn{};
    deepMetamorphicColumn.sedimentMassPerSquareMeter = 2'000.0 * sedimentDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.continentalFelsicMassPerSquareMeter =
        68'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.oceanicBasaltMassPerSquareMeter = 12'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(deepMetamorphicColumn);
    const auto deepIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, deepMetamorphicColumn, 1'600.0,
                                                                gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double uncompactedThickness = 2'000.0 + 68'000.0 + 12'000.0;
    const auto deepDisabledAtGravity = evaluateColumnEquilibriumIsostasy(
        isothermalMantle, deepMetamorphicColumn, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, true, false);
    requireSimulationCondition(
        failureCount,
        std::abs(ridgeIsostasy.airyCrustalBuoyancyMeters - expectedRidgeAiry) < 1.0e-9 &&
            std::abs(cratonIsostasy.airyCrustalBuoyancyMeters - expectedCratonAiry) < 1.0e-9 &&
            std::abs(ridgeIsostasy.mohoDepthMeters - 7'000.0) < 1.0e-9 &&
            std::abs(cratonIsostasy.mohoDepthMeters - 35'000.0) < 1.0e-9 &&
            cratonIsostasy.airyCrustalBuoyancyMeters > ridgeIsostasy.airyCrustalBuoyancyMeters + 5'000.0 &&
            deepIsostasy.mohoDepthMeters < uncompactedThickness - 2'000.0 &&
            std::abs(deepDisabledAtGravity.mohoDepthMeters - deepIsostasy.mohoDepthMeters) < 1.0e-12 &&
            deepDisabledAtGravity.equilibriumElevationMeters == 0.0,
        "Airy balance matches shallow basalt/craton exactly and compacts deep >0.70/1.60 GPa metamorphic roots");

    // 2. Thermal Pratt lithospheric subsidence: mature 100 Myr ocean subsides significantly below a young 1 Myr ridge.
    secularThermal::SecularThermalCellState cooledOceanThermal = isothermalMantle;
    cooledOceanThermal.surfaceTemperatureKelvin = 288.0;
    CrustCellState youngOcean = ridgeBasalt;
    youngOcean.plateThermalAgeSeconds = 1.0e6 * secondsPerYear;
    youngOcean.crustMeanTemperatureKelvin = 950.0;
    CrustCellState oldOcean = ridgeBasalt;
    oldOcean.plateThermalAgeSeconds = 100.0e6 * secondsPerYear;
    oldOcean.crustMeanTemperatureKelvin = 500.0;
    const auto youngOceanIsostasy = evaluateColumnEquilibriumIsostasy(cooledOceanThermal, youngOcean, 1'600.0,
                                                                      gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto oldOceanIsostasy = evaluateColumnEquilibriumIsostasy(cooledOceanThermal, oldOcean, 1'600.0,
                                                                    gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double ridgeToAbyssalDropMeters =
        youngOceanIsostasy.equilibriumElevationMeters - oldOceanIsostasy.equilibriumElevationMeters;
    requireSimulationCondition(
        failureCount,
        youngOceanIsostasy.thermalPrattSubsidenceMeters < 0.0 &&
            oldOceanIsostasy.thermalPrattSubsidenceMeters < youngOceanIsostasy.thermalPrattSubsidenceMeters &&
            ridgeToAbyssalDropMeters > 1'000.0 && ridgeToAbyssalDropMeters < 2'500.0,
        "Thermal Pratt cooling subsides 100 Myr oceanic crust 1.0-2.5 km (dry) below a young 1 Myr mid-ocean ridge");

    // 3. Dynamic topography: symmetric over plumes/downwellings, C1 smooth across phi in [0.25, 0.40], zero when off.
    secularThermal::SecularThermalCellState hotPlumeThermal = cooledOceanThermal;
    hotPlumeThermal.mantlePotentialTemperatureKelvin = 1'720.0;
    secularThermal::SecularThermalCellState coldDownwellingThermal = cooledOceanThermal;
    coldDownwellingThermal.mantlePotentialTemperatureKelvin = 1'480.0;
    secularThermal::SecularThermalCellState halfRampedMushThermal = hotPlumeThermal;
    halfRampedMushThermal.mantleMeltFraction = 0.325;
    secularThermal::SecularThermalCellState fluidMagmaThermal = hotPlumeThermal;
    fluidMagmaThermal.mantleMeltFraction = 0.80;
    const auto plumeIsostasy = evaluateColumnEquilibriumIsostasy(hotPlumeThermal, oldOcean, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto downwellingIsostasy = evaluateColumnEquilibriumIsostasy(
        coldDownwellingThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto rampedIsostasy = evaluateColumnEquilibriumIsostasy(halfRampedMushThermal, oldOcean, 1'600.0,
                                                                  gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto magmaIsostasy = evaluateColumnEquilibriumIsostasy(fluidMagmaThermal, oldOcean, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto disabledConvectionIsostasy = evaluateColumnEquilibriumIsostasy(
        hotPlumeThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, false);
    const double expectedPlumeDynamic =
        dynamicTopographyAdmittanceFactor * thermalExpansivity * upperMantleDynamicTopographyDepthMeters * 120.0;
    requireSimulationCondition(
        failureCount,
        std::abs(plumeIsostasy.dynamicTopographyMeters - expectedPlumeDynamic) < 1.0e-9 &&
            std::abs(downwellingIsostasy.dynamicTopographyMeters + expectedPlumeDynamic) < 1.0e-9 &&
            std::abs(rampedIsostasy.dynamicTopographyMeters - 0.5 * expectedPlumeDynamic) < 1.0e-9 &&
            magmaIsostasy.dynamicTopographyMeters == 0.0 && disabledConvectionIsostasy.dynamicTopographyMeters == 0.0,
        "Convective dynamic topography matches G*alpha*H*dT, C1-ramps across [0.25, 0.40], and vanishes when off");

    // 4. Subduction trench flexure: exact Winkler volume & ceiling + zero-gravity ablation.
    constexpr double edgeLength = 300'000.0;
    constexpr double slabPull = 6.0e12;
    const auto trenchIsostasy = evaluateColumnEquilibriumIsostasy(
        cooledOceanThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, slabPull * edgeLength, 2.0e11, true);
    const auto cappedTrench = evaluateColumnEquilibriumIsostasy(
        cooledOceanThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, slabPull * edgeLength, 1.0e9, true);
    const auto zeroGravityIsostasy = evaluateColumnEquilibriumIsostasy(cooledOceanThermal, continentalCraton, 1'600.0,
                                                                       0.0, slabPull * edgeLength, 2.0e11, true);
    const double expectedWinklerVolume = -(subductionTrenchFlexuralLoadMultiplier * slabPull * edgeLength) /
                                         (mantleDensity * gravityMetersPerSecondSquared);
    requireSimulationCondition(
        failureCount,
        std::abs(trenchIsostasy.trenchFlexureMeters * 2.0e11 - expectedWinklerVolume) < 1.0 &&
            cappedTrench.trenchFlexureMeters == -maximumTrenchFlexuralDepressionMeters &&
            zeroGravityIsostasy.equilibriumElevationMeters == 0.0 && zeroGravityIsostasy.mohoDepthMeters > 34'000.0,
        "Subduction trench flexure conserves exact Winkler volume with elastic ceiling while g=0 yields zero relief");

    // 5. Exact unconditional exponential viscoelastic relaxation across 0 s, 1 s, 1 * tau_iso, and 5 Myr.
    const double zeroStepElevation =
        computeRelaxedIsostaticElevationMeters(-1'500.0, 3'500.0, 0.0, isostaticRelaxationTimescaleSeconds);
    const double oneTauElevation = computeRelaxedIsostaticElevationMeters(
        0.0, 1'000.0, isostaticRelaxationTimescaleSeconds, isostaticRelaxationTimescaleSeconds);
    const double expectedOneTau = 1'000.0 * (1.0 - std::exp(-1.0));
    const double oneSecondElevation =
        computeRelaxedIsostaticElevationMeters(0.0, 1'000.0, 1.0, isostaticRelaxationTimescaleSeconds);
    const double expectedOneSecond = 1'000.0 * (1.0 / isostaticRelaxationTimescaleSeconds);
    const double geologicalStepElevation = computeRelaxedIsostaticElevationMeters(
        -2'000.0, 3'500.0, 5.0e6 * secondsPerYear, isostaticRelaxationTimescaleSeconds);
    requireSimulationCondition(
        failureCount,
        zeroStepElevation == -1'500.0 && std::abs(oneTauElevation - expectedOneTau) < 1.0e-11 &&
            std::abs(oneSecondElevation - expectedOneSecond) < 1.0e-12 && geologicalStepElevation == 3'500.0,
        "Viscoelastic isostatic relaxation preserves elevation at dt=0 and matches 1-exp(-dt/tau) at 1 s, 20 kyr, 5 "
        "Myr");
}

void verifyAtomicRejectionFineMeshTrenchAndNonUniformHypsometry(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double gravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared;
    constexpr double mantleDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;

    // 1. Mesh-independent trench Winkler volume on coarse vs fine cell area (with neighbor flexural spread on fine).
    const auto makeTwoCellTrenchGrid = [](double cellAreaSquareMeters, double neighborDistanceMeters) {
        sphere::VoronoiSphereGrid grid{};
        grid.totalCellCount = 3U;
        grid.cellAreasSquareMeters = {cellAreaSquareMeters, cellAreaSquareMeters, cellAreaSquareMeters};
        grid.totalSurfaceAreaSquareMeters = 3.0 * cellAreaSquareMeters;
        grid.edges = {
            {.firstCellIndex = 0U,
             .secondCellIndex = 1U,
             .edgeLengthMeters = 100'000.0,
             .centerDistanceMeters = 50'000.0},
            {.firstCellIndex = 1U,
             .secondCellIndex = 2U,
             .edgeLengthMeters = 100'000.0,
             .centerDistanceMeters = neighborDistanceMeters},
        };
        grid.cellPolygonVertexCounts = {1U, 2U, 1U};
        grid.cellIncidentEdgeIndices = {{0U}, {0U, 1U}, {1U}};
        grid.cellIncidentEdgeSigns = {{1}, {-1, 1}, {-1}};
        return grid;
    };
    const auto evaluateIntegratedTrenchVolume = [&](const sphere::VoronoiSphereGrid& grid) {
        std::vector<secularThermal::SecularThermalCellState> thermal(3U);
        CrustPlanetState crust{};
        crust.cells.resize(3U);
        crust.edges.resize(2U);
        for (std::size_t cellIndex = 0U; cellIndex < 3U; ++cellIndex) {
            thermal[cellIndex].mantlePotentialTemperatureKelvin = 1'600.0;
            thermal[cellIndex].surfaceTemperatureKelvin = 1'600.0;
            crust.cells[cellIndex].oceanicBasaltMassPerSquareMeter =
                7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
            crust.cells[cellIndex].crustMeanTemperatureKelvin = 1'600.0;
            refreshDerivedCrustCellProperties(crust.cells[cellIndex]);
        }
        crust.edges[0U].boundaryRole = CrustBoundaryRole::OceanicSubduction;
        crust.edges[0U].subductingSide = 1; // Cell 1 subducts under cell 0; cell 2 is same-plate neighbor.
        crust.edges[0U].slabPullForcePerMeterNewtons = 1.0e12;
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(grid);
        const bool ok = advancePlanetaryIsostasyPlanetState(grid, thermal, crust, 1'600.0,
                                                            gravityMetersPerSecondSquared, true, true, 1.0e15, state);
        double integratedVolume = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < 3U; ++cellIndex) {
            integratedVolume += grid.cellAreasSquareMeters[cellIndex] * state.cells[cellIndex].trenchFlexureMeters;
        }
        return std::pair{ok, std::pair{integratedVolume, state.cells[2U].trenchFlexureMeters}};
    };
    const auto coarseGrid = makeTwoCellTrenchGrid(2.0e10, 150'000.0); // A/L = 200 km > 70 km
    const auto fineGrid = makeTwoCellTrenchGrid(5.0e9, 50'000.0);     // A/L = 50 km < 70 km -> spreads to cell 2
    const auto [coarseOk, coarseResult] = evaluateIntegratedTrenchVolume(coarseGrid);
    const auto [fineOk, fineResult] = evaluateIntegratedTrenchVolume(fineGrid);
    const double expectedVolume = -(subductionTrenchFlexuralLoadMultiplier * 1.0e12 * 100'000.0) /
                                  (mantleDensity * gravityMetersPerSecondSquared);
    requireSimulationCondition(
        failureCount,
        coarseOk && fineOk && std::abs(coarseResult.first - expectedVolume) < 1.0 &&
            std::abs(fineResult.first - expectedVolume) < 1.0 && coarseResult.second == 0.0 &&
            fineResult.second < -10.0,
        "Subduction trench integrated Winkler volume stays invariant across coarse and fine meshes");

    // 2. Late-cell NaN/overflow atomic rejection + disabled-isostasy freeze over already-evolved non-flat terrain.
    std::vector<secularThermal::SecularThermalCellState> thermal(3U);
    CrustPlanetState crust{};
    crust.cells.resize(3U);
    crust.edges.resize(2U);
    for (std::size_t cellIndex = 0U; cellIndex < 3U; ++cellIndex) {
        thermal[cellIndex].mantlePotentialTemperatureKelvin = 1'600.0;
        thermal[cellIndex].surfaceTemperatureKelvin = 300.0;
        crust.cells[cellIndex].oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        crust.cells[cellIndex].crustMeanTemperatureKelvin = 600.0;
        refreshDerivedCrustCellProperties(crust.cells[cellIndex]);
    }
    crust.cells[0U].continentalFelsicMassPerSquareMeter = 40'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    refreshDerivedCrustCellProperties(crust.cells[0U]);
    PlanetaryIsostasyPlanetState evolved = initializePlanetaryIsostasyState(coarseGrid);
    const bool evolvedOk = advancePlanetaryIsostasyPlanetState(
        coarseGrid, thermal, crust, 1'600.0, gravityMetersPerSecondSquared, true, true, 1.0e15, evolved);
    const PlanetaryIsostasyPlanetState snapshotBeforeBadStep = evolved;

    auto poisonedThermal = thermal;
    poisonedThermal[2U].mantleMeltFraction = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedBadCell = !advancePlanetaryIsostasyPlanetState(
        coarseGrid, poisonedThermal, crust, 1'600.0, gravityMetersPerSecondSquared, true, true, 1.0e12, evolved);
    const bool unchangedAfterCellRejection = arePlanetaryIsostasyStatesBitIdentical(evolved, snapshotBeforeBadStep);

    auto poisonedCrust = crust;
    poisonedCrust.edges[0U].boundaryRole = CrustBoundaryRole::OceanicSubduction;
    poisonedCrust.edges[0U].subductingSide = 1;
    poisonedCrust.edges[0U].slabPullForcePerMeterNewtons = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedBadEdge = !advancePlanetaryIsostasyPlanetState(
        coarseGrid, thermal, poisonedCrust, 1'600.0, gravityMetersPerSecondSquared, true, true, 1.0e12, evolved);
    const bool unchangedAfterEdgeRejection = arePlanetaryIsostasyStatesBitIdentical(evolved, snapshotBeforeBadStep);

    PlanetaryIsostasyPlanetState frozen = evolved;
    const bool disabledFreezeOk = advancePlanetaryIsostasyPlanetState(
        coarseGrid, thermal, crust, 1'600.0, gravityMetersPerSecondSquared, true, false, 1.0e15, frozen);
    requireSimulationCondition(
        failureCount,
        evolvedOk && rejectedBadCell && unchangedAfterCellRejection && rejectedBadEdge && unchangedAfterEdgeRejection &&
            disabledFreezeOk && frozen.cells[0U].surfaceElevationMeters == evolved.cells[0U].surfaceElevationMeters &&
            frozen.cells[0U].isostaticAdjustmentRateMetersPerSecond == 0.0 &&
            frozen.cells[0U].mohoDepthMeters == evolved.cells[0U].mohoDepthMeters,
        "Standalone isostasy step rejects late NaN inputs atomically and freezes non-flat relief cleanly when "
        "disabled");

    // 3. Non-uniform-area hypsometry bin weights & bimodal peak verification.
    sphere::VoronoiSphereGrid unevenGrid{};
    unevenGrid.totalCellCount = 3U;
    unevenGrid.cellAreasSquareMeters = {5.0e11, 2.0e11, 3.0e11};
    unevenGrid.totalSurfaceAreaSquareMeters = 1.0e12;
    PlanetaryIsostasyPlanetState unevenState = initializePlanetaryIsostasyState(unevenGrid);
    unevenState.cells[0U].surfaceElevationMeters = -2'500.0; // bin 5 -> 50% area
    unevenState.cells[1U].surfaceElevationMeters = 500.0;    // bin 8 -> 20% area
    unevenState.cells[2U].surfaceElevationMeters = 3'500.0;  // bin 11 -> 30% area
    CrustPlanetState unevenCrust{};
    unevenCrust.cells.resize(3U);
    unevenCrust.cells[2U].continentalFelsicMassPerSquareMeter =
        35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    refreshDerivedCrustCellProperties(unevenCrust.cells[2U]);
    summarizePlanetaryIsostasyState(unevenGrid, unevenCrust, unevenState);
    requireSimulationCondition(
        failureCount,
        std::abs(unevenState.hypsometricAreaFractions[5U] - 0.50) < 1.0e-12 &&
            std::abs(unevenState.hypsometricAreaFractions[8U] - 0.20) < 1.0e-12 &&
            std::abs(unevenState.hypsometricAreaFractions[11U] - 0.30) < 1.0e-12 &&
            unevenState.oceanicModalElevationMeters == -2'500.0 &&
            unevenState.continentalModalElevationMeters == 3'500.0 &&
            unevenState.hypsometricBimodalitySeparationMeters == 6'000.0,
        "Non-uniform-area hypsometric summary weights individual elevation bins and modes exactly");
}

void verifyPlanetaryVolumeConservationAndHypsometry(int& failureCount) {
    using namespace planetaryIsostasy;
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const double fullAgeSeconds = chronology::planetGenerationYears * secondsPerYear;

    // Full 4.568 Gyr L=3 (642 cells) planetary hypsometry + ablations (~3.2 s).
    const auto evolvedState = evaluateSecularThermalPlanetAtAge({.subdivisionLevel = 3U}, fullAgeSeconds);
    const auto& isostasy = evolvedState.isostasy;
    const double histogramSum =
        std::accumulate(isostasy.hypsometricAreaFractions.begin(), isostasy.hypsometricAreaFractions.end(), 0.0);
    std::printf("[planetary-isostasy] L=3 @4.568Gyr: min=%+.0f m, oc_mean=%+.0f m (mode=%+.0f m), "
                "cont_mean=%+.0f m (mode=%+.0f m), max=%+.0f m, moho=%.1f/%.1f km, mean=%.2e m, hist=%.12f\n",
                isostasy.minimumElevationMeters, isostasy.meanOceanicElevationMeters,
                isostasy.oceanicModalElevationMeters, isostasy.meanContinentalElevationMeters,
                isostasy.continentalModalElevationMeters, isostasy.maximumElevationMeters,
                isostasy.meanMohoDepthMeters * 1.0e-3, isostasy.maximumMohoDepthMeters * 1.0e-3,
                isostasy.meanElevationMeters, histogramSum);
    requireSimulationCondition(
        failureCount,
        evolvedState.lastAdvanceSucceeded && std::abs(isostasy.meanElevationMeters) < 1.0e-11 &&
            std::abs(histogramSum - 1.0) < 1.0e-12 &&
            isostasy.meanContinentalElevationMeters > isostasy.meanOceanicElevationMeters + 3'000.0 &&
            isostasy.hypsometricBimodalitySeparationMeters >= 3'000.0 && isostasy.minimumElevationMeters < -2'000.0 &&
            isostasy.maximumElevationMeters > 2'500.0 &&
            isostasy.maximumMohoDepthMeters > isostasy.meanMohoDepthMeters + 10'000.0,
        "4.568 Gyr planet develops bimodal continental/oceanic hypsometry with exact zero-mean datum");

    // Disabled isostasy, disabled convection, and zero-gravity ablations.
    SecularThermalConfiguration zeroGravityConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    const auto zeroGravityState = evaluateSecularThermalPlanetAtAge(zeroGravityConfiguration, 200.0e6 * secondsPerYear);
    SecularThermalConfiguration disabledIsostasyConfiguration{.subdivisionLevel =
                                                                  sphere::coarsePostImpactSubdivisionLevel};
    disabledIsostasyConfiguration.enablePlanetaryIsostasy = false;
    const auto disabledState =
        evaluateSecularThermalPlanetAtAge(disabledIsostasyConfiguration, 200.0e6 * secondsPerYear);
    SecularThermalConfiguration noConvectionConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    noConvectionConfiguration.enableMantleConvection = false;
    const auto noConvectionState =
        evaluateSecularThermalPlanetAtAge(noConvectionConfiguration, 200.0e6 * secondsPerYear);
    bool noConvectionHasZeroDynamicTopography = noConvectionState.lastAdvanceSucceeded;
    for (const auto& cell : noConvectionState.isostasy.cells) {
        noConvectionHasZeroDynamicTopography &= cell.dynamicTopographyMeters == 0.0;
    }
    requireSimulationCondition(
        failureCount,
        zeroGravityState.lastAdvanceSucceeded && zeroGravityState.isostasy.minimumElevationMeters == 0.0 &&
            zeroGravityState.isostasy.maximumElevationMeters == 0.0 && disabledState.lastAdvanceSucceeded &&
            disabledState.isostasy.minimumElevationMeters == 0.0 &&
            disabledState.isostasy.maximumElevationMeters == 0.0 && noConvectionHasZeroDynamicTopography,
        "Zero-gravity, disabled-isostasy, and disabled-convection ablations respect physical isolation invariants");
}

} // namespace

int runPlanetaryIsostasyTests() {
    int failureCount = 0;
    verifyAiryPrattDynamicAndTrenchUnitLaws(failureCount);
    verifyAtomicRejectionFineMeshTrenchAndNonUniformHypsometry(failureCount);
    verifyPlanetaryVolumeConservationAndHypsometry(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
