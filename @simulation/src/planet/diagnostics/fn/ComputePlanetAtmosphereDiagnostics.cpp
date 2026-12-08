#include "planet/diagnostics/fn/ComputePlanetAtmosphereDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

void populatePlanetAtmosphereDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double surfaceVolumetricHeatCapacityJoulesPerCubicMeterKelvin,
    PlanetDiagnostics& diagnostics
) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    double totalLowerMassKilograms = 0.0;
    double totalUpperMassKilograms = 0.0;
    double totalLowerThermalEnergyJoules = 0.0;
    double totalUpperThermalEnergyJoules = 0.0;
    double totalOutgassedMassKilograms = 0.0;
    double totalOutgassedEnergyJoules = 0.0;
    double totalCellRadiatedDepthTemperatureArea = 0.0;
    double totalCellAbsorbedSolarDepthTemperatureArea = 0.0;
    double totalAtmosphereRadiatedEnergyJoules = 0.0;
    double totalAtmosphereAbsorbedSolarEnergyJoules = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass =
            (cellIndex < state.atmosphereLowerLayerMassKilogramsPerSquareMeter.size())
                ? std::max(state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
                : 0.0;
        const double upperMass =
            (cellIndex < state.atmosphereUpperLayerMassKilogramsPerSquareMeter.size())
                ? std::max(state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
                : 0.0;
        const double lowerEnthalpy =
            (cellIndex < state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter.size())
                ? state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double upperEnthalpy =
            (cellIndex < state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter.size())
                ? state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double outgassedMass =
            (cellIndex < state.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter.size())
                ? state.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter[cellIndex]
                : 0.0;
        const double outgassedEnergy =
            (cellIndex < state.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter.size())
                ? state.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double cellRadiatedDepthTemperature =
            (cellIndex < state.cumulativeRadiatedDepthTemperature.size())
                ? state.cumulativeRadiatedDepthTemperature[cellIndex]
                : 0.0;
        const double cellAbsorbedSolarDepthTemperature =
            (cellIndex < state.cumulativeAbsorbedSolarDepthTemperature.size())
                ? state.cumulativeAbsorbedSolarDepthTemperature[cellIndex]
                : 0.0;
        const double radiatedEnergy =
            (cellIndex < state.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter.size())
                ? state.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double absorbedSolarEnergy =
            (cellIndex < state.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter.size())
                ? state.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter[cellIndex]
                : 0.0;

        totalLowerMassKilograms += cellArea * lowerMass;
        totalUpperMassKilograms += cellArea * upperMass;
        totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        totalOutgassedMassKilograms += cellArea * outgassedMass;
        totalOutgassedEnergyJoules += cellArea * outgassedEnergy;
        totalCellRadiatedDepthTemperatureArea += cellArea * cellRadiatedDepthTemperature;
        totalCellAbsorbedSolarDepthTemperatureArea += cellArea * cellAbsorbedSolarDepthTemperature;
        totalAtmosphereRadiatedEnergyJoules += cellArea * radiatedEnergy;
        totalAtmosphereAbsorbedSolarEnergyJoules += cellArea * absorbedSolarEnergy;
    }

    const double specificHeatCapacity =
        configuration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    diagnostics.totalAtmosphereMassKilograms = totalLowerMassKilograms + totalUpperMassKilograms;
    diagnostics.totalOutgassedAtmosphereMassKilograms = totalOutgassedMassKilograms;
    diagnostics.totalOutgassedAtmosphereEnergyJoules = totalOutgassedEnergyJoules;
    diagnostics.relativeAtmosphereMassDrift = computeRelativeAtmosphereMassDrift(
        diagnostics.totalAtmosphereMassKilograms,
        state.initialTotalAtmosphereMassKilograms,
        totalOutgassedMassKilograms
    );
    diagnostics.meanSurfaceAtmosphericPressurePascals =
        (grid.totalSurfaceAreaSquareMeters > 0.0)
            ? ((diagnostics.totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters) *
               configuration.surfaceGravityMetersPerSecondSquared)
            : 0.0;
    diagnostics.totalLowerAtmosphereThermalEnergyJoules = totalLowerThermalEnergyJoules;
    diagnostics.totalUpperAtmosphereThermalEnergyJoules = totalUpperThermalEnergyJoules;
    diagnostics.meanLowerAtmosphereTemperatureKelvin =
        (totalLowerMassKilograms > 0.0 && specificHeatCapacity > 0.0)
            ? (totalLowerThermalEnergyJoules / (specificHeatCapacity * totalLowerMassKilograms))
            : 0.0;
    diagnostics.meanUpperAtmosphereTemperatureKelvin =
        (totalUpperMassKilograms > 0.0 && specificHeatCapacity > 0.0)
            ? (totalUpperThermalEnergyJoules / (specificHeatCapacity * totalUpperMassKilograms))
            : 0.0;

    // Combine disjoint per-cell vacuum (cell ledger) and active-atmosphere (TOA ledger) budgets,
    // matching ComputeGpuPlanetDiagnostics across vacuum, active, vacuum->outgassing, and partial-outgassing states.
    const double perCellRadiatedEnergyJoules =
        surfaceVolumetricHeatCapacityJoulesPerCubicMeterKelvin * totalCellRadiatedDepthTemperatureArea;
    const double perCellAbsorbedSolarEnergyJoules =
        surfaceVolumetricHeatCapacityJoulesPerCubicMeterKelvin * totalCellAbsorbedSolarDepthTemperatureArea;
    const double activeAtmosphereRadiatedEnergyJoules =
        configuration.physicsToggles.enablePlanetaryAtmosphere ? totalAtmosphereRadiatedEnergyJoules : 0.0;
    const double activeAtmosphereAbsorbedSolarEnergyJoules =
        configuration.physicsToggles.enablePlanetaryAtmosphere ? totalAtmosphereAbsorbedSolarEnergyJoules : 0.0;

    if (totalCellRadiatedDepthTemperatureArea != 0.0 || activeAtmosphereRadiatedEnergyJoules != 0.0) {
        diagnostics.totalRadiatedEnergyJoules =
            perCellRadiatedEnergyJoules + activeAtmosphereRadiatedEnergyJoules;
    }
    if (totalCellAbsorbedSolarDepthTemperatureArea != 0.0 || activeAtmosphereAbsorbedSolarEnergyJoules != 0.0) {
        diagnostics.totalAbsorbedSolarEnergyJoules =
            perCellAbsorbedSolarEnergyJoules + activeAtmosphereAbsorbedSolarEnergyJoules;
    }
}

} // namespace derivean::simulation::planet
