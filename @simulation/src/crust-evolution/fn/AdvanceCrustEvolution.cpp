#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustSubcycleTransport.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/UpdateCrustMassLedger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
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
                                      CrustPlanetState& crustState) {
    if (grid.totalCellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || thermalCells.size() != grid.totalCellCount ||
        plateState.cells.size() != grid.totalCellCount || plateState.edges.size() != grid.edges.size() ||
        crustState.cells.size() != grid.totalCellCount || crustState.edges.size() != grid.edges.size() ||
        !std::isfinite(meanMantlePotentialTemperatureKelvin) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 ||
        !std::isfinite(elapsedEndSeconds) || !std::isfinite(plateState.maximumPlateSpeedMetersPerSecond) ||
        plateState.maximumPlateSpeedMetersPerSecond < 0.0 || !areCrustInputColumnsValid(crustState)) {
        return false;
    }

    // Stage into a candidate copy so any numerical, Courant, or mass-ledger rejection leaves crustState bit-identical.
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

    // 1. At initial magma-ocean lockup, extract a primordial mafic quench crust conservatively from the BSE mantle.
    const double currentTotalCrustMass = workingState.massLedger.totalOceanicBasaltMassKilograms +
                                         workingState.massLedger.totalContinentalFelsicMassKilograms +
                                         workingState.massLedger.totalSedimentMassKilograms;
    if (currentTotalCrustMass <= minimumCrustMassColumnKilogramsPerSquareMeter * grid.totalSurfaceAreaSquareMeters) {
        for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double primordialThickness =
                computeRidgeDecompressionCrustThicknessMeters(thermalCells[cellIndex].mantlePotentialTemperatureKelvin);
            const double requestedMass = oceanicBasaltDensityKilogramsPerCubicMeter * primordialThickness *
                                         grid.cellAreasSquareMeters[cellIndex];
            const double extractedMass = std::min(std::max(0.0, availableMantleMass), std::max(0.0, requestedMass));
            workingState.cells[cellIndex].oceanicBasaltMassPerSquareMeter +=
                extractedMass * grid.cellInverseAreasPerSquareMeter[cellIndex];
            workingState.cells[cellIndex].lithosphereAgeSeconds = 0.0;
            workingState.cells[cellIndex].plateThermalAgeSeconds = 0.0;
            refreshDerivedCrustCellProperties(workingState.cells[cellIndex]);
            stepBasaltAdded += extractedMass;
            availableMantleMass -= extractedMass;
        }
    }

    if (stepDeltaSeconds > 0.0) {
        // 2. Map plate Euler poles per cell and enforce strict Courant subcycle budget (rejecting overflow for
        // halving).
        const double maximumCourant = (plateState.maximumPlateSpeedMetersPerSecond * stepDeltaSeconds) /
                                      std::max(1.0, grid.minimumCellWidthMeters);
        const double requiredSubcyclesDouble = std::ceil(maximumCourant / crustAdvectionMaximumCourantNumber);
        if (!std::isfinite(requiredSubcyclesDouble) ||
            requiredSubcyclesDouble > static_cast<double>(crustMaximumAdvectionSubcycles)) {
            return false;
        }
        const std::size_t subcycleCount = static_cast<std::size_t>(std::max(1.0, requiredSubcyclesDouble));
        const double subcycleDeltaSeconds = stepDeltaSeconds / static_cast<double>(subcycleCount);

        std::unordered_map<std::uint32_t, math::Vector3Double> angularVelocityByPlate;
        for (const auto& record : plateState.plates) {
            angularVelocityByPlate.emplace(record.plateIdentifier, record.eulerPoleAngularVelocityRadiansPerSecond);
        }
        std::vector<math::Vector3Double> cellAngularVelocities(grid.totalCellCount, math::Vector3Double{});
        for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            if (const auto found = angularVelocityByPlate.find(plateState.cells[cellIndex].plateIdentifier);
                found != angularVelocityByPlate.end()) {
                cellAngularVelocities[cellIndex] = found->second;
            }
        }

        std::vector<double> edgeRidgeThicknessMeters(grid.edges.size(), 0.0);
        std::vector<double> stepHotspotAddedKilograms(grid.totalCellCount, 0.0);
        std::vector<double> stepArcAddedKilograms(grid.totalCellCount, 0.0);
        std::vector<double> stepOrogenicContinentalDeltaKilograms(grid.totalCellCount, 0.0);
        std::vector<double> stepEdgeSubductedBasaltKilograms(grid.edges.size(), 0.0);
        std::vector<double> stepEdgeArcFelsicKilograms(grid.edges.size(), 0.0);
        std::vector<std::int8_t> stepEdgeFluxSubductingSide(grid.edges.size(), 0);
        std::vector<std::uint8_t> stepEdgeFluxPolarityMixed(grid.edges.size(), 0U);
        CrustStepRateAccumulators stepAccumulators{
            .cellHotspotAddedKilograms = stepHotspotAddedKilograms,
            .cellArcAddedKilograms = stepArcAddedKilograms,
            .cellOrogenicContinentalDeltaKilograms = stepOrogenicContinentalDeltaKilograms,
            .edgeSubductedBasaltKilograms = stepEdgeSubductedBasaltKilograms,
            .edgeArcFelsicKilograms = stepEdgeArcFelsicKilograms,
            .edgeFluxSubductingSide = stepEdgeFluxSubductingSide,
            .edgeFluxPolarityMixed = stepEdgeFluxPolarityMixed,
        };

        for (std::size_t subcycle = 0U; subcycle < subcycleCount; ++subcycle) {
            evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState, surfaceGravityMetersPerSecondSquared,
                                                  true, workingState);
            for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
                edgeRidgeThicknessMeters[edgeIndex] = workingState.edges[edgeIndex].ridgeCrustProductionMeters;
            }
            CrustSubcycleRates subcycleRates{};
            const double subcycleEndSeconds = std::max(
                0.0, elapsedEndSeconds - stepDeltaSeconds + subcycleDeltaSeconds * static_cast<double>(subcycle + 1U));
            if (!applyCrustEvolutionSubcycle(
                    grid, thermalCells, plateState, cellAngularVelocities, edgeRidgeThicknessMeters,
                    meanMantlePotentialTemperatureKelvin, surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
                    subcycleEndSeconds, availableMantleMass, workingState, subcycleRates, stepAccumulators)) {
                return false;
            }
            stepBasaltAdded += subcycleRates.mantleToBasaltDeltaKilograms;
            stepBasaltRecycled += subcycleRates.basaltToMantleRecycledDeltaKilograms;
            stepContinentalAdded += subcycleRates.mantleToContinentalDeltaKilograms;
            stepContinentalRecycled += subcycleRates.continentalToMantleRecycledDeltaKilograms;
            stepSedimentRecycled += subcycleRates.sedimentToMantleRecycledDeltaKilograms;
        }

        const double inverseStepDelta = 1.0 / stepDeltaSeconds;
        for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            auto& cell = workingState.cells[cellIndex];
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            cell.hotspotVolcanicFluxKilogramsPerSquareMeterSecond =
                stepHotspotAddedKilograms[cellIndex] * inverseArea * inverseStepDelta;
            cell.arcMagmatismFluxKilogramsPerSquareMeterSecond =
                stepArcAddedKilograms[cellIndex] * inverseArea * inverseStepDelta;
            cell.orogenicThickeningRateMetersPerSecond =
                (stepOrogenicContinentalDeltaKilograms[cellIndex] * inverseArea /
                 continentalFelsicDensityKilogramsPerCubicMeter) *
                inverseStepDelta;
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            auto& edgeState = workingState.edges[edgeIndex];
            edgeState.fluxSubductingSide = stepEdgeFluxSubductingSide[edgeIndex];
            edgeState.subductedBasaltFluxKilogramsPerSecond =
                stepEdgeSubductedBasaltKilograms[edgeIndex] * inverseStepDelta;
            edgeState.arcFelsicProductionKilogramsPerSecond = stepEdgeArcFelsicKilograms[edgeIndex] * inverseStepDelta;
        }
    }

    // 3. Recompute final end-state boundary roles / slab pull and validate exact mass conservation before commit.
    const double previousTotalMass = workingState.massLedger.currentMantleMassKilograms +
                                     workingState.massLedger.totalOceanicBasaltMassKilograms +
                                     workingState.massLedger.totalContinentalFelsicMassKilograms +
                                     workingState.massLedger.totalSedimentMassKilograms;
    evaluateCrustBoundaryRolesAndSlabPull(grid, thermalCells, plateState, surfaceGravityMetersPerSecondSquared, true,
                                          workingState);
    summarizeCrustPlanetState(grid, elapsedEndSeconds, workingState);
    if (!updateCrustMassLedger(workingState, previousTotalMass, stepBasaltAdded, stepBasaltRecycled,
                               stepContinentalAdded, stepContinentalRecycled, stepSedimentRecycled)) {
        return false;
    }

    crustState = std::move(workingState);
    return true;
}

} // namespace derivean::simulation::crustEvolution
