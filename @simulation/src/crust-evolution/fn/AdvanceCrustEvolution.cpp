#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustSubcycleTransport.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/ExtractPrimordialQuenchCrust.hpp"
#include "crust-evolution/fn/PlanCrustEdgeTransport.hpp"
#include "crust-evolution/fn/UpdateCrustMassLedger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::crustEvolution {

CrustPlanetState initializeCrustPlanetState(const sphere::VoronoiSphereGrid& grid,
                                            double initialTotalSilicateMassKilograms) {
    CrustPlanetState state{};
    state.cells.resize(grid.totalCellCount);
    state.edges.resize(grid.edges.size());
    state.massLedger.initialTotalSilicateMassKilograms = sanitizeNonNegativeFinite(initialTotalSilicateMassKilograms);
    state.massLedger.currentMantleMassKilograms = state.massLedger.initialTotalSilicateMassKilograms;
    return state;
}

bool advanceCrustEvolutionPlanetState(const sphere::VoronoiSphereGrid& grid,
                                      std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                      const tectonicPlates::TectonicPlatePlanetState& plateState,
                                      double meanMantlePotentialTemperatureKelvin,
                                      double surfaceGravityMetersPerSecondSquared, bool isMagmaOceanLockedUp,
                                      bool enableCrustEvolution, double stepDeltaSeconds, double elapsedEndSeconds,
                                      CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling,
                                      CrustSubcycleWorkspace* subcycleWorkspace) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || thermalCells.size() != cellCount ||
        plateState.cells.size() != cellCount || plateState.edges.size() != grid.edges.size() ||
        crustState.cells.size() != cellCount || crustState.edges.size() != grid.edges.size() ||
        !std::isfinite(meanMantlePotentialTemperatureKelvin) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 ||
        !std::isfinite(elapsedEndSeconds) || !std::isfinite(plateState.maximumPlateSpeedMetersPerSecond) ||
        plateState.maximumPlateSpeedMetersPerSecond < 0.0 || !areCrustInputColumnsValid(crustState)) {
        return false;
    }

    // Stage candidate copies of both crust and optional upper-mantle thermal spans for 100% atomic rollback on failure.
    std::vector<double> candidateUpperMasses;
    std::vector<double> candidateUpperEnthalpies;
    std::vector<double> candidateUpperRadiogenic;
    MantleCrustThermalCoupling workingCoupling{};
    MantleCrustThermalCoupling* workingCouplingPointer = nullptr;
    if (thermalCoupling != nullptr) {
        if (!std::isfinite(thermalCoupling->lowerMantleColumnMassKilogramsPerSquareMeter) ||
            thermalCoupling->lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
            !std::isfinite(thermalCoupling->instantaneousRadiogenicPowerWattsPerKilogram) ||
            thermalCoupling->instantaneousRadiogenicPowerWattsPerKilogram < 0.0 ||
            thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter.size() != cellCount ||
            thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter.size() != cellCount ||
            thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter.size() != cellCount ||
            thermalCoupling->lowerMantleRadiogenicMassesPerSquareMeter.size() != cellCount) {
            return false;
        }
        candidateUpperMasses.assign(thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter.begin(),
                                    thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter.end());
        candidateUpperEnthalpies.assign(thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter.begin(),
                                        thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter.end());
        candidateUpperRadiogenic.assign(thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter.begin(),
                                        thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter.end());
        workingCoupling = {
            .lowerMantleColumnMassKilogramsPerSquareMeter =
                thermalCoupling->lowerMantleColumnMassKilogramsPerSquareMeter,
            .instantaneousRadiogenicPowerWattsPerKilogram =
                thermalCoupling->instantaneousRadiogenicPowerWattsPerKilogram,
            .upperMantleColumnMassesKilogramsPerSquareMeter = candidateUpperMasses,
            .upperMantleEnthalpiesJoulesPerSquareMeter = candidateUpperEnthalpies,
            .upperMantleRadiogenicMassesPerSquareMeter = candidateUpperRadiogenic,
            .lowerMantleRadiogenicMassesPerSquareMeter = thermalCoupling->lowerMantleRadiogenicMassesPerSquareMeter,
        };
        workingCouplingPointer = &workingCoupling;
    }

    CrustPlanetState workingState = crustState;
    for (auto& edgeState : workingState.edges) {
        edgeState.fluxSubductingSide = 0;
        edgeState.subductedBasaltFluxKilogramsPerSecond = 0.0;
        edgeState.arcFelsicProductionKilogramsPerSecond = 0.0;
    }
    for (auto& cell : workingState.cells) {
        cell.hotspotVolcanicFluxKilogramsPerSquareMeterSecond = 0.0;
        cell.arcMagmatismFluxKilogramsPerSquareMeterSecond = 0.0;
        cell.orogenicThickeningRateMetersPerSecond = 0.0;
        cell.slabCoolingHeatFluxWattsPerSquareMeter = 0.0;
    }

    if (!enableCrustEvolution || !isMagmaOceanLockedUp) {
        evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState, surfaceGravityMetersPerSecondSquared,
                                              false, workingState);
        summarizeCrustPlanetState(grid, elapsedEndSeconds, workingState);
        crustState = std::move(workingState);
        return true;
    }

    double stepBasaltAdded = 0.0;
    double stepBasaltRecycled = 0.0;
    double stepContinentalAdded = 0.0;
    double stepContinentalRecycled = 0.0;
    double stepSedimentRecycled = 0.0;
    double availableMantleMass = std::max(0.0, workingState.massLedger.currentMantleMassKilograms);

    // 1. At initial magma-ocean lockup, extract a primordial primitive mafic quench crust conservatively from mantle.
    const double currentTotalCrustMass = workingState.massLedger.totalOceanicBasaltMassKilograms +
                                         workingState.massLedger.totalContinentalFelsicMassKilograms +
                                         workingState.massLedger.totalSedimentMassKilograms;
    if (currentTotalCrustMass <= minimumCrustMassColumnKilogramsPerSquareMeter * grid.totalSurfaceAreaSquareMeters &&
        !extractPrimordialQuenchCrust(grid, thermalCells, workingState, workingCouplingPointer, availableMantleMass,
                                      stepBasaltAdded)) {
        return false;
    }

    if (stepDeltaSeconds > 0.0) {
        const double maximumCourant = (plateState.maximumPlateSpeedMetersPerSecond * stepDeltaSeconds) /
                                      std::max(1.0, grid.minimumCellWidthMeters);
        const double requiredSubcyclesDouble = std::ceil(maximumCourant / crustAdvectionMaximumCourantNumber);
        if (!std::isfinite(requiredSubcyclesDouble) ||
            requiredSubcyclesDouble > static_cast<double>(crustMaximumAdvectionSubcycles)) {
            return false;
        }
        const std::size_t subcycleCount = static_cast<std::size_t>(std::max(1.0, requiredSubcyclesDouble));
        const double subcycleDeltaSeconds = stepDeltaSeconds / static_cast<double>(subcycleCount);

        std::vector<math::Vector3Double> cellAngularVelocities(cellCount, math::Vector3Double{});
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const std::uint32_t plateIdentifier = plateState.cells[cellIndex].plateIdentifier;
            for (const auto& record : plateState.plates) {
                if (record.plateIdentifier == plateIdentifier) {
                    cellAngularVelocities[cellIndex] = record.eulerPoleAngularVelocityRadiansPerSecond;
                    break;
                }
            }
        }

        std::vector<double> stepHotspotAddedKilograms(cellCount, 0.0);
        std::vector<double> stepArcAddedKilograms(cellCount, 0.0);
        std::vector<double> stepOrogenicContinentalDeltaKilograms(cellCount, 0.0);
        std::vector<double> stepSlabCoolingJoules(cellCount, 0.0);
        std::vector<double> stepEdgeSubductedBasaltKilograms(grid.edges.size(), 0.0);
        std::vector<double> stepEdgeArcFelsicKilograms(grid.edges.size(), 0.0);
        std::vector<std::int8_t> stepEdgeFluxSubductingSide(grid.edges.size(), 0);
        std::vector<std::uint8_t> stepEdgeFluxPolarityMixed(grid.edges.size(), 0U);
        CrustStepRateAccumulators stepAccumulators{
            .cellHotspotAddedKilograms = stepHotspotAddedKilograms,
            .cellArcAddedKilograms = stepArcAddedKilograms,
            .cellOrogenicContinentalDeltaKilograms = stepOrogenicContinentalDeltaKilograms,
            .cellSlabCoolingJoules = stepSlabCoolingJoules,
            .edgeSubductedBasaltKilograms = stepEdgeSubductedBasaltKilograms,
            .edgeArcFelsicKilograms = stepEdgeArcFelsicKilograms,
            .edgeFluxSubductingSide = stepEdgeFluxSubductingSide,
            .edgeFluxPolarityMixed = stepEdgeFluxPolarityMixed,
        };

        CrustSubcycleWorkspace localSubcycleWorkspace{};
        CrustSubcycleWorkspace& activeWorkspace =
            subcycleWorkspace != nullptr ? *subcycleWorkspace : localSubcycleWorkspace;
        precomputeCrustEdgeStokesFluxRates(
            grid, plateState, cellAngularVelocities, activeWorkspace.edgeFirstStokesFluxRate,
            activeWorkspace.edgeSecondStokesFluxRate, activeWorkspace.activeBoundaryEdgeIndices);
        evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState, surfaceGravityMetersPerSecondSquared,
                                              true, workingState);
        for (std::size_t subcycle = 0U; subcycle < subcycleCount; ++subcycle) {
            if (subcycle > 0U) {
                evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState,
                                                      surfaceGravityMetersPerSecondSquared, true, workingState,
                                                      &activeWorkspace.activeBoundaryEdgeIndices);
            }
            CrustSubcycleRates subcycleRates{};
            const double subcycleEndSeconds = std::max(
                0.0, elapsedEndSeconds - stepDeltaSeconds + subcycleDeltaSeconds * static_cast<double>(subcycle + 1U));
            if (!applyCrustEvolutionSubcycle(
                    grid, thermalCells, plateState, meanMantlePotentialTemperatureKelvin,
                    surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds, subcycleEndSeconds, availableMantleMass,
                    workingState, workingCouplingPointer, activeWorkspace, subcycleRates, stepAccumulators)) {
                return false;
            }
            stepBasaltAdded += subcycleRates.mantleToBasaltDeltaKilograms;
            stepBasaltRecycled += subcycleRates.basaltToMantleRecycledDeltaKilograms;
            stepContinentalAdded += subcycleRates.mantleToContinentalDeltaKilograms;
            stepContinentalRecycled += subcycleRates.continentalToMantleRecycledDeltaKilograms;
            stepSedimentRecycled += subcycleRates.sedimentToMantleRecycledDeltaKilograms;
        }

        const double inverseStepDelta = 1.0 / stepDeltaSeconds;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& cell = workingState.cells[cellIndex];
            if (workingCouplingPointer != nullptr) {
                refreshCrustTemperatureAndRadiogenicFlux(
                    cell, workingCouplingPointer->instantaneousRadiogenicPowerWattsPerKilogram);
            }
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            cell.hotspotVolcanicFluxKilogramsPerSquareMeterSecond =
                stepHotspotAddedKilograms[cellIndex] * inverseArea * inverseStepDelta;
            cell.arcMagmatismFluxKilogramsPerSquareMeterSecond =
                stepArcAddedKilograms[cellIndex] * inverseArea * inverseStepDelta;
            cell.orogenicThickeningRateMetersPerSecond =
                (stepOrogenicContinentalDeltaKilograms[cellIndex] * inverseArea /
                 continentalFelsicDensityKilogramsPerCubicMeter) *
                inverseStepDelta;
            cell.slabCoolingHeatFluxWattsPerSquareMeter =
                stepSlabCoolingJoules[cellIndex] * inverseArea * inverseStepDelta;
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            auto& edgeState = workingState.edges[edgeIndex];
            edgeState.fluxSubductingSide = stepEdgeFluxSubductingSide[edgeIndex];
            edgeState.subductedBasaltFluxKilogramsPerSecond =
                stepEdgeSubductedBasaltKilograms[edgeIndex] * inverseStepDelta;
            edgeState.arcFelsicProductionKilogramsPerSecond = stepEdgeArcFelsicKilograms[edgeIndex] * inverseStepDelta;
        }
    }

    const double previousTotalMass = workingState.massLedger.currentMantleMassKilograms +
                                     workingState.massLedger.totalOceanicBasaltMassKilograms +
                                     workingState.massLedger.totalContinentalFelsicMassKilograms +
                                     workingState.massLedger.totalSedimentMassKilograms;
    evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState, surfaceGravityMetersPerSecondSquared, true,
                                          workingState);
    summarizeCrustPlanetState(grid, elapsedEndSeconds, workingState);
    if (!updateCrustMassLedger(grid, workingState, workingCouplingPointer, previousTotalMass, stepBasaltAdded,
                               stepBasaltRecycled, stepContinentalAdded, stepContinentalRecycled,
                               stepSedimentRecycled)) {
        return false;
    }

    if (thermalCoupling != nullptr) {
        std::copy(candidateUpperMasses.begin(), candidateUpperMasses.end(),
                  thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter.begin());
        std::copy(candidateUpperEnthalpies.begin(), candidateUpperEnthalpies.end(),
                  thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter.begin());
        std::copy(candidateUpperRadiogenic.begin(), candidateUpperRadiogenic.end(),
                  thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter.begin());
    }
    crustState = std::move(workingState);
    return true;
}

} // namespace derivean::simulation::crustEvolution
