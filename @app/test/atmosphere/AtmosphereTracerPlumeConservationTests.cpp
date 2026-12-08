#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereTracerPlumeConservation(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3851ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.enableVerticalTracerExchange = false;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 86400.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = 10.0 * 86400.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 290.0;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto& grid = worldState.planetGrid;
    auto& initialState = worldState.initialPlanetState;

    constexpr double lowerSpecificEnthalpy = 9.0e5;
    constexpr double upperSpecificEnthalpy = 6.0e5;
    constexpr double lowerZonalSpeed = 24.0;
    constexpr double upperZonalSpeed = 60.0;
    double expectedAcceptedLowerMass = 0.0;
    double expectedAcceptedUpperMass = 0.0;
    double expectedAcceptedEnthalpy = 0.0;
    std::uint32_t airlessPendingCellCount = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto& eastTangent = grid.cellEastTangents[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];

        // Create an airless south polar cap carrying pending tracer sources to verify airless rejection.
        if (direction.coordinateY < -0.94) {
            initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = 0.0;
            initialState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = 5.0;
            initialState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                5.0 * lowerSpecificEnthalpy;
            initialState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = 0.2;
            initialState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                0.2 * upperSpecificEnthalpy;
            ++airlessPendingCellCount;
            continue;
        }

        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - direction.coordinateY * direction.coordinateY));
        const double lowerMass = initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        initialState.atmosphereLowerLayerMomentumComponentX[cellIndex] =
            lowerMass * lowerZonalSpeed * cosineLatitude * eastTangent.coordinateX;
        initialState.atmosphereLowerLayerMomentumComponentY[cellIndex] =
            lowerMass * lowerZonalSpeed * cosineLatitude * eastTangent.coordinateY;
        initialState.atmosphereLowerLayerMomentumComponentZ[cellIndex] =
            lowerMass * lowerZonalSpeed * cosineLatitude * eastTangent.coordinateZ;
        initialState.atmosphereUpperLayerMomentumComponentX[cellIndex] =
            upperMass * upperZonalSpeed * cosineLatitude * eastTangent.coordinateX;
        initialState.atmosphereUpperLayerMomentumComponentY[cellIndex] =
            upperMass * upperZonalSpeed * cosineLatitude * eastTangent.coordinateY;
        initialState.atmosphereUpperLayerMomentumComponentZ[cellIndex] =
            upperMass * upperZonalSpeed * cosineLatitude * eastTangent.coordinateZ;

        const double lowerPlumeDot = direction.coordinateX;
        if (lowerPlumeDot > 0.985) {
            const double massLoading = 4.0 * ((lowerPlumeDot - 0.985) / 0.015);
            const double enthalpyLoading = massLoading * lowerSpecificEnthalpy;
            initialState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = massLoading;
            initialState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                enthalpyLoading;
            expectedAcceptedLowerMass += cellArea * massLoading;
            expectedAcceptedEnthalpy += cellArea * enthalpyLoading;
        }

        const double upperPlumeDot = 0.7071067811865476 * (direction.coordinateX + direction.coordinateY);
        if (upperPlumeDot > 0.985) {
            const double massLoading = 0.08 * ((upperPlumeDot - 0.985) / 0.015);
            const double enthalpyLoading = massLoading * upperSpecificEnthalpy;
            initialState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = massLoading;
            initialState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                enthalpyLoading;
            expectedAcceptedUpperMass += cellArea * massLoading;
            expectedAcceptedEnthalpy += cellArea * enthalpyLoading;
        }
    }

    const auto baselineDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, worldState.planetConfiguration, initialState
    );
    initialState.initialTotalAtmosphereMassKilograms = baselineDiagnostics.totalAtmosphereMassKilograms;
    initialState.initialTotalLowerAtmosphereThermalEnergyJoules =
        baselineDiagnostics.totalLowerAtmosphereThermalEnergyJoules;
    initialState.initialTotalUpperAtmosphereThermalEnergyJoules =
        baselineDiagnostics.totalUpperAtmosphereThermalEnergyJoules;
    initialState.initialTotalAtmosphereKineticEnergyJoules = baselineDiagnostics.totalAtmosphereKineticEnergyJoules;
    initialState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules =
        baselineDiagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules;
    worldState.currentPlanetState = initialState;
    worldState.latestPlanetDiagnostics = baselineDiagnostics;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 8, 21600.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& state = worldState.currentPlanetState;
    bool allFiniteNonNegative = true;
    bool allPendingCleared = true;
    bool airlessSourcesRejected = true;
    double lowerPlumeEastwardWeightedSum = 0.0;
    double lowerPlumeMassSum = 0.0;
    double upperPlumeEastwardWeightedSum = 0.0;
    double upperPlumeMassSum = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double lowerSuspended = state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double upperSuspended = state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerDeposited = state.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double upperRemoved = state.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerEnthalpy = state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex];
        const double upperEnthalpy = state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex];
        if (!std::isfinite(lowerSuspended) || !std::isfinite(upperSuspended) ||
            !std::isfinite(lowerDeposited) || !std::isfinite(upperRemoved) ||
            !std::isfinite(lowerEnthalpy) || !std::isfinite(upperEnthalpy) ||
            lowerSuspended < 0.0 || upperSuspended < 0.0 ||
            lowerDeposited < 0.0 || upperRemoved < 0.0 ||
            lowerEnthalpy < 0.0 || upperEnthalpy < 0.0) {
            allFiniteNonNegative = false;
            break;
        }
        if (state.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] != 0.0 ||
            state.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] != 0.0) {
            allPendingCleared = false;
        }
        if (grid.cellDirections[cellIndex].coordinateY < -0.94 &&
            (state.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] > 0.0 ||
             state.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] > 0.0)) {
            airlessSourcesRejected = false;
        }

        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double eastwardAngleRadians = std::atan2(-direction.coordinateZ, direction.coordinateX);
        lowerPlumeEastwardWeightedSum += cellArea * lowerSuspended * eastwardAngleRadians;
        lowerPlumeMassSum += cellArea * lowerSuspended;
        upperPlumeEastwardWeightedSum += cellArea * upperSuspended * eastwardAngleRadians;
        upperPlumeMassSum += cellArea * upperSuspended;
    }

    const double lowerEastwardShiftRadians = lowerPlumeEastwardWeightedSum / std::max(lowerPlumeMassSum, 1.0);
    const double upperEastwardShiftRadians = upperPlumeEastwardWeightedSum / std::max(upperPlumeMassSum, 1.0);
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double expectedTotalAcceptedMass = expectedAcceptedLowerMass + expectedAcceptedUpperMass;
    const double sourceMassRelativeError =
        std::abs(diagnostics.totalAtmosphereTracerSourceMassKilograms - expectedTotalAcceptedMass) /
        std::max(expectedTotalAcceptedMass, 1.0);
    const double sourceEnthalpyRelativeError =
        std::abs(diagnostics.totalAtmosphereTracerSourceEnthalpyJoules - expectedAcceptedEnthalpy) /
        std::max(expectedAcceptedEnthalpy, 1.0);

    const bool passed =
        airlessPendingCellCount > 50U &&
        allFiniteNonNegative &&
        allPendingCleared &&
        airlessSourcesRejected &&
        sourceMassRelativeError < 1.0e-5 &&
        sourceEnthalpyRelativeError < 1.0e-5 &&
        lowerEastwardShiftRadians > 0.35 &&
        upperEastwardShiftRadians > 0.35 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber <=
            options.atmosphereConfiguration.maximumAtmosphereCourantNumber &&
        diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms > 0.70 * expectedAcceptedLowerMass &&
        diagnostics.totalUpperAtmosphereRemovedTracerMassKilograms > 0.14 * expectedAcceptedUpperMass &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-8;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (plume conservation): finite=%d cleared=%d airlessRejected=%d "
            "sourceError=%.2e/%.2e shift(lower/upper)=%.3f/%.3f rad courant=%.3f deposited=%.3e/%.3e removed=%.3e/%.3e "
            "tracerDrift(mass/enthalpy)=%.2e/%.2e airMassDrift=%.2e\n",
            allFiniteNonNegative ? 1 : 0, allPendingCleared ? 1 : 0, airlessSourcesRejected ? 1 : 0,
            sourceMassRelativeError, sourceEnthalpyRelativeError,
            lowerEastwardShiftRadians, upperEastwardShiftRadians,
            diagnostics.atmosphereCourantFriedrichsLewyNumber,
            diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms, expectedAcceptedLowerMass,
            diagnostics.totalUpperAtmosphereRemovedTracerMassKilograms, expectedAcceptedUpperMass,
            diagnostics.relativeAtmosphereTracerMassDrift, diagnostics.relativeAtmosphereTracerEnthalpyDrift,
            diagnostics.relativeAtmosphereMassDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] dual plume (+2d, airlessGuard=%u cells, courant=%.3f): shift(lower/upper)=+%.2f/+%.2f rad "
        "massDrift=%+.2e enthalpyDrift=%+.2e\n",
        airlessPendingCellCount, diagnostics.atmosphereCourantFriedrichsLewyNumber,
        lowerEastwardShiftRadians, upperEastwardShiftRadians,
        diagnostics.relativeAtmosphereTracerMassDrift, diagnostics.relativeAtmosphereTracerEnthalpyDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
