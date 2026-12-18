// Cohesive multi-seed continent-cycle free-evolution diagnostic (~260 lines): verifies 4-family mass conservation
// (including CEB-26 bolide ingress), non-negativity, SPD preconditioner stability, and 1T == 4T parity across seeds.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/CrustalHydrationHelpers.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Multi-seed free-evolution diagnostic (Seeds 42, 7, 137 on L=3/L=5 to 20 Myr, dry vs BSE-hydrated 0.5 wt%
// oceanic crust): checks strictly < 1e-13 4-family conservation, nonPos == 0, non-negativity, and 1T == 4T parity.
inline void runMultiSeedDryVsHydratedFreeEvolutionDiagnostic(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(3U, 5U);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Multi-seed diagnostic acquires L=3 -> L=5 hierarchy");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();

    struct SeedModeDiagnostic {
        std::uint64_t seed = 0U;
        double finalFelsicMassKilograms = 0.0;
        double peakFelsicThicknessMeters = 0.0;
        double totalSubductedMassKilograms = 0.0;
        double totalArcEmplacedMassKilograms = 0.0;
        double totalDegassedWaterKilograms = 0.0;
        double totalMantleRecycledWaterKilograms = 0.0;
        double threeDimensionalUpperMantleWaterKilograms = 0.0;
        double maximumFamilyConservationRelativeError = 0.0;
        std::uint32_t nonPositivePreconditionerEvents = 0U;
        bool allStepsValid = false;
    };

    const auto sumThreeDimensionalFamilies = [&](const world::MaterialFields& currentFields) noexcept {
        std::array<world::CompensatedSum, 4U> familySums{};
        for (const auto& entry : currentFields.components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
            if (equation != nullptr && equation->conservedChemicalFamily >= 1U &&
                equation->conservedChemicalFamily <= 4U) {
                world::accumulate(familySums[equation->conservedChemicalFamily - 1U], entry.kilograms);
            }
        }
        return std::array<double, 4U>{world::combined(familySums[0]), world::combined(familySums[1]),
                                      world::combined(familySums[2]), world::combined(familySums[3])};
    };

    core::WorkQueue sharedWorkQueue{8U};
    core::WorkQueue fourThreadParityQueue{4U};

    const auto runSingleSeedMode = [&](std::uint64_t seed, bool hydrated, bool verifySingleVsFourParity,
                                       bool& singleMatchesFourOut) {
        SeedModeDiagnostic report{.seed = seed};
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = seed;
        initializationConfiguration.subdivisionLevel = 3U;
        initializationConfiguration.radialLayerCount = 8U;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        if (!initialized) {
            return report;
        }

        world::MaterialFields fields = *initialized->matter->fields;
        std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
        const auto initialSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            fields, states, laws, time::ExactSeconds{0}, thermalConfiguration, &sharedWorkQueue);
        auto initializedSurface = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkins);
        if (!initializedSurface) {
            return report;
        }
        crustalSurface::CrustalSurfaceState surfaceState = std::move(*initializedSurface);
        if (hydrated) {
            static_cast<void>(crustalSurface::seedHydratedOceanicCrustBoundWater(surfaceGrid, lookup, 0.5, surfaceState,
                                                                                 7000.0, false));
            auto synchronized = crustalSurface::synchronizeSurfaceBoundWaterToThreeDimensionalShell(
                surfaceGrid, *mapping, surfaceState, laws, fields, states, &sharedWorkQueue);
            if (!synchronized) {
                return report;
            }
        }

        const auto initialFamilies = sumThreeDimensionalFamilies(fields);
        std::array<world::CompensatedSum, 4U> externalImpactorFamilies{};
        std::optional<crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
        const std::int64_t stepDurationSeconds = static_cast<std::int64_t>(5.0 * oneMillionYearsSeconds);
        const std::int64_t halfDurationSeconds = stepDurationSeconds / 2;

        bool valid = true;
        for (std::uint32_t step = 0U; step < 4U; ++step) {
            const std::int64_t beginSeconds = static_cast<std::int64_t>(step) * stepDurationSeconds;
            const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                                   time::ExactSeconds{halfDurationSeconds}};
            const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                      time::ExactSeconds{stepDurationSeconds}};
            const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                    time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

            auto radialResult = radialMechanics::evolveRadialMechanics(fields, states, fullInterval, laws,
                                                                       radialConfiguration, {}, &sharedWorkQueue);
            auto thermalFirst =
                radialResult
                    ? thermalEvolution::evolveThermalState(radialResult->fields, radialResult->states, firstHalf, laws,
                                                           thermalConfiguration, {}, &sharedWorkQueue)
                    : std::unexpected(std::string{"radialResult failed"});
            if (!thermalFirst) {
                valid = false;
                break;
            }
            const auto* morphologyPointer = morphologyMemory ? &(*morphologyMemory) : nullptr;
            core::WorkQueue* stepQueue =
                (verifySingleVsFourParity && step == 1U) ? &fourThreadParityQueue : &sharedWorkQueue;
            auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
                thermalFirst->fields, thermalFirst->states, fullInterval, laws, tectonicsConfiguration, {}, stepQueue,
                morphologyPointer, &surfaceState);
            if (verifySingleVsFourParity && step == 1U) {
                auto singleTectonics = crustalTectonics::evolveConvectionAndTectonics(
                    thermalFirst->fields, thermalFirst->states, fullInterval, laws, tectonicsConfiguration, {}, nullptr,
                    morphologyPointer, &surfaceState);
                singleMatchesFourOut =
                    singleTectonics.has_value() && tectonicsResult.has_value() &&
                    singleTectonics->crustalSurface == tectonicsResult->crustalSurface &&
                    singleTectonics->fields.components == tectonicsResult->fields.components &&
                    singleTectonics->fields.internalEnergyJoules == tectonicsResult->fields.internalEnergyJoules;
            }
            if (!tectonicsResult) {
                valid = false;
                break;
            }
            report.nonPositivePreconditionerEvents += tectonicsResult->plateSolverNonPositivePreconditionerEventCount;
            report.totalSubductedMassKilograms += tectonicsResult->subductedCrustMassKilograms;
            report.totalArcEmplacedMassKilograms += tectonicsResult->arcEmplacedCrustMassKilograms;
            world::accumulate(externalImpactorFamilies[0],
                              tectonicsResult->ledger.externalImpactorMetallicMassKilograms);
            world::accumulate(externalImpactorFamilies[1],
                              tectonicsResult->ledger.externalImpactorSilicateMassKilograms);
            world::accumulate(externalImpactorFamilies[2],
                              tectonicsResult->ledger.externalImpactorVolatileMassKilograms);
            world::accumulate(externalImpactorFamilies[3],
                              tectonicsResult->ledger.externalImpactorHydrousMassKilograms);
            auto thermalSecond =
                thermalEvolution::evolveThermalState(tectonicsResult->fields, tectonicsResult->states, secondHalf, laws,
                                                     thermalConfiguration, {}, &sharedWorkQueue);
            if (!thermalSecond) {
                valid = false;
                break;
            }
            fields = std::move(thermalSecond->fields);
            states = std::move(thermalSecond->states);
            surfaceState = std::move(tectonicsResult->crustalSurface);
            morphologyMemory = std::move(tectonicsResult->morphologyMemory);
        }

        const auto finalFamilies = sumThreeDimensionalFamilies(fields);
        for (std::size_t family = 0U; family < 4U; ++family) {
            const double expectedFamilyMass =
                initialFamilies[family] + world::combined(externalImpactorFamilies[family]);
            const double relativeError =
                std::abs(finalFamilies[family] - expectedFamilyMass) / std::max(expectedFamilyMass, 1.0);
            report.maximumFamilyConservationRelativeError =
                std::max(report.maximumFamilyConservationRelativeError, relativeError);
        }

        bool finiteAndNonNegative = true;
        for (std::uint32_t cell = 0U; cell < surfaceState.cellCount; ++cell) {
            const double water = crustalSurface::computeCellTotalBoundWaterMassPerSquareMeter(surfaceState, cell);
            const float upper = surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell];
            if (!std::isfinite(water) || water < 0.0 || !std::isfinite(upper) || upper < 0.0F) {
                finiteAndNonNegative = false;
                break;
            }
        }
        world::CompensatedSum upperMantleWaterSum{};
        const std::uint32_t upperMantleLayer = fields.radialLayerCount - 2U;
        for (std::uint32_t columnIndex = 0U; columnIndex < fields.grid->totalCellCount; ++columnIndex) {
            const std::uint32_t mantleCell =
                world::columnCellIndex(columnIndex, upperMantleLayer, fields.radialLayerCount);
            for (const auto& entry : world::componentsAt(fields, mantleCell)) {
                if (entry.component == thermodynamics::waterComponent) {
                    world::accumulate(upperMantleWaterSum, entry.kilograms);
                }
            }
        }
        report.finalFelsicMassKilograms =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, surfaceState, felsicKey);
        report.peakFelsicThicknessMeters = static_cast<double>(
            *std::ranges::max_element(surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]));
        report.totalDegassedWaterKilograms = surfaceState.totalDegassedWaterMassKilograms;
        report.totalMantleRecycledWaterKilograms = surfaceState.totalMantleRecycledWaterMassKilograms;
        report.threeDimensionalUpperMantleWaterKilograms = world::combined(upperMantleWaterSum);
        report.allStepsValid = valid && finiteAndNonNegative;
        return report;
    };

    constexpr std::array<std::uint64_t, 3U> seeds{42ULL, 7ULL, 137ULL};
    bool allRunsClean = true;
    bool seed42HydratedParity = false;
    if (currentTest.verbose) {
        std::printf("[Multi-Seed L=3/L=5 20 Myr Dry vs BSE-Hydrated (0.5 wt%% H2O)]\n"
                    "seed | mode     | felsic_kg  | peakFelsic_m | subducted_kg | arc_kg     | "
                    "degasH2O_kg | recycH2O_kg | K2_H2O_kg  | nonPos | famErr\n");
    }
    for (const std::uint64_t seed : seeds) {
        for (const bool hydrated : {false, true}) {
            bool parityUnused = false;
            const bool checkParityNow = (seed == 42ULL && hydrated);
            const auto report =
                runSingleSeedMode(seed, hydrated, checkParityNow, checkParityNow ? seed42HydratedParity : parityUnused);
            allRunsClean = allRunsClean && report.allStepsValid && report.nonPositivePreconditionerEvents == 0U &&
                           report.maximumFamilyConservationRelativeError < 1.0e-13;
            if (currentTest.verbose) {
                std::printf(
                    "%4llu | %-8s | %10.3e | %12.1f | %12.3e | %10.3e | %11.3e | %11.3e | %10.3e | %6u | %.2e\n",
                    static_cast<unsigned long long>(report.seed), hydrated ? "hydrated" : "dry",
                    report.finalFelsicMassKilograms, report.peakFelsicThicknessMeters,
                    report.totalSubductedMassKilograms, report.totalArcEmplacedMassKilograms,
                    report.totalDegassedWaterKilograms, report.totalMantleRecycledWaterKilograms,
                    report.threeDimensionalUpperMantleWaterKilograms, report.nonPositivePreconditionerEvents,
                    report.maximumFamilyConservationRelativeError);
            }
        }
    }
    if (currentTest.verbose) {
        std::printf("  Seed 42 hydrated 1T == 4T bitwise parity: %d\n", seed42HydratedParity ? 1 : 0);
    }

    requireSimulationCondition(
        failures, allRunsClean && seed42HydratedParity,
        "Multi-seed (42, 7, 137) L=3/L=5 20 Myr dry vs BSE-hydrated (0.5 wt%) free evolution maintains < 1e-13 "
        "4-family conservation, nonPos == 0, non-negativity, and 1T == 4T bitwise parity");
}

} // namespace derivean::simulation::test::continentCycle
