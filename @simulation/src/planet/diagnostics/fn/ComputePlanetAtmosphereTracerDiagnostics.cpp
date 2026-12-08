#include "planet/diagnostics/fn/ComputePlanetAtmosphereTracerDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planet {

namespace {

double readOptionalCellScalar(const std::vector<double>& field, std::uint32_t cellIndex) noexcept {
    return (cellIndex < field.size()) ? field[cellIndex] : 0.0;
}

} // namespace

void populatePlanetAtmosphereTracerDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    PlanetDiagnostics& diagnostics
) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    double totalLowerSuspendedMassKilograms = 0.0;
    double totalUpperSuspendedMassKilograms = 0.0;
    double totalLowerDepositedMassKilograms = 0.0;
    double totalUpperRemovedMassKilograms = 0.0;
    double totalSourceMassKilograms = 0.0;
    double totalTracerEnthalpyJoules = 0.0;
    double totalSourceEnthalpyJoules = 0.0;
    double maximumOpticalDepth = 0.0;
    bool hasActiveAirborneOrPendingTracer = false;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double rawLowerSuspendedMass =
            readOptionalCellScalar(state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter, cellIndex);
        const double rawUpperSuspendedMass =
            readOptionalCellScalar(state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter, cellIndex);
        const double rawPendingLowerSourceMass =
            readOptionalCellScalar(state.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex);
        const double rawPendingUpperSourceMass =
            readOptionalCellScalar(state.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex);
        if (!(rawLowerSuspendedMass <= 0.0) || !(rawUpperSuspendedMass <= 0.0) ||
            !(rawPendingLowerSourceMass <= 0.0) || !(rawPendingUpperSourceMass <= 0.0)) {
            hasActiveAirborneOrPendingTracer = true;
        }
        const double lowerSuspendedMass = std::max(rawLowerSuspendedMass, 0.0);
        const double upperSuspendedMass = std::max(rawUpperSuspendedMass, 0.0);
        const double lowerDepositedMass = std::max(
            readOptionalCellScalar(state.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter, cellIndex),
            0.0
        );
        const double upperRemovedMass = std::max(
            readOptionalCellScalar(state.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter, cellIndex),
            0.0
        );
        const double lowerSourceMass = std::max(
            readOptionalCellScalar(state.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex),
            0.0
        );
        const double upperSourceMass = std::max(
            readOptionalCellScalar(state.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex),
            0.0
        );

        const double lowerSuspendedEnthalpy = readOptionalCellScalar(
            state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellIndex
        );
        const double upperSuspendedEnthalpy = readOptionalCellScalar(
            state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellIndex
        );
        const double lowerDepositedEnthalpy = readOptionalCellScalar(
            state.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter, cellIndex
        );
        const double upperRemovedEnthalpy = readOptionalCellScalar(
            state.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter, cellIndex
        );
        const double lowerSourceEnthalpy = readOptionalCellScalar(
            state.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex
        );
        const double upperSourceEnthalpy = readOptionalCellScalar(
            state.atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex
        );

        totalLowerSuspendedMassKilograms += cellArea * lowerSuspendedMass;
        totalUpperSuspendedMassKilograms += cellArea * upperSuspendedMass;
        totalLowerDepositedMassKilograms += cellArea * lowerDepositedMass;
        totalUpperRemovedMassKilograms += cellArea * upperRemovedMass;
        totalSourceMassKilograms += cellArea * (lowerSourceMass + upperSourceMass);
        totalTracerEnthalpyJoules +=
            cellArea * (lowerSuspendedEnthalpy + upperSuspendedEnthalpy + lowerDepositedEnthalpy + upperRemovedEnthalpy);
        totalSourceEnthalpyJoules += cellArea * (lowerSourceEnthalpy + upperSourceEnthalpy);

        const double cellOpticalDepth = computeAtmosphereTracerOpticalDepth(
            configuration.atmosphereConfiguration, lowerSuspendedMass, upperSuspendedMass
        );
        maximumOpticalDepth = std::max(maximumOpticalDepth, cellOpticalDepth);
    }

    const double totalTracerMassKilograms =
        totalLowerSuspendedMassKilograms + totalUpperSuspendedMassKilograms +
        totalLowerDepositedMassKilograms + totalUpperRemovedMassKilograms;

    diagnostics.totalLowerAtmosphereSuspendedTracerMassKilograms = totalLowerSuspendedMassKilograms;
    diagnostics.totalUpperAtmosphereSuspendedTracerMassKilograms = totalUpperSuspendedMassKilograms;
    diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms = totalLowerDepositedMassKilograms;
    diagnostics.totalUpperAtmosphereRemovedTracerMassKilograms = totalUpperRemovedMassKilograms;
    diagnostics.totalAtmosphereTracerSourceMassKilograms = totalSourceMassKilograms;
    diagnostics.relativeAtmosphereTracerMassDrift = computeRelativeAtmosphereTracerBudgetDrift(
        totalTracerMassKilograms,
        state.initialTotalAtmosphereTracerMassKilograms,
        totalSourceMassKilograms
    );
    diagnostics.totalAtmosphereTracerEnthalpyJoules = totalTracerEnthalpyJoules;
    diagnostics.totalAtmosphereTracerSourceEnthalpyJoules = totalSourceEnthalpyJoules;
    diagnostics.relativeAtmosphereTracerEnthalpyDrift = computeRelativeAtmosphereTracerBudgetDrift(
        totalTracerEnthalpyJoules,
        state.initialTotalAtmosphereTracerEnthalpyJoules,
        totalSourceEnthalpyJoules
    );
    diagnostics.maximumAtmosphereTracerOpticalDepth = maximumOpticalDepth;
    diagnostics.hasActiveAirborneOrPendingAtmosphereTracer = hasActiveAirborneOrPendingTracer;
}

} // namespace derivean::simulation::planet
