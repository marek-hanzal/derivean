#include "planet/diagnostics/fn/ComputePlanetAtmosphereDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetAtmosphereTracerDiagnostics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

void populatePlanetAtmosphereDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double surfaceVolumetricHeatCapacityJoulesPerCubicMeterKelvin,
    PlanetDiagnostics& diagnostics
) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double minimumMassDivisor = std::max(
        configuration.atmosphereConfiguration.minimumRegularizationColumnMassKilogramsPerSquareMeter,
        1.0e-6
    );
    const double gravity = std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0);
    double totalLowerMassKilograms = 0.0;
    double totalUpperMassKilograms = 0.0;
    double totalLowerThermalEnergyJoules = 0.0;
    double totalUpperThermalEnergyJoules = 0.0;
    double totalAtmosphereKineticEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalOutgassedSurfaceGeopotentialEnergyJoules = 0.0;
    double totalSurfaceGeopotentialWorkJoules = 0.0;
    double maximumLowerWindSpeedMetersPerSecond = 0.0;
    double maximumUpperWindSpeedMetersPerSecond = 0.0;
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
        const double lowerMomentumX =
            (cellIndex < state.atmosphereLowerLayerMomentumComponentX.size())
                ? state.atmosphereLowerLayerMomentumComponentX[cellIndex]
                : 0.0;
        const double lowerMomentumY =
            (cellIndex < state.atmosphereLowerLayerMomentumComponentY.size())
                ? state.atmosphereLowerLayerMomentumComponentY[cellIndex]
                : 0.0;
        const double lowerMomentumZ =
            (cellIndex < state.atmosphereLowerLayerMomentumComponentZ.size())
                ? state.atmosphereLowerLayerMomentumComponentZ[cellIndex]
                : 0.0;
        const double upperMomentumX =
            (cellIndex < state.atmosphereUpperLayerMomentumComponentX.size())
                ? state.atmosphereUpperLayerMomentumComponentX[cellIndex]
                : 0.0;
        const double upperMomentumY =
            (cellIndex < state.atmosphereUpperLayerMomentumComponentY.size())
                ? state.atmosphereUpperLayerMomentumComponentY[cellIndex]
                : 0.0;
        const double upperMomentumZ =
            (cellIndex < state.atmosphereUpperLayerMomentumComponentZ.size())
                ? state.atmosphereUpperLayerMomentumComponentZ[cellIndex]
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
        const double outgassedSurfaceGeopotential =
            (cellIndex < state.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter.size())
                ? state.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double surfaceGeopotentialWork =
            (cellIndex < state.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter.size())
                ? state.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter[cellIndex]
                : 0.0;
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex]))
            : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0)
            : 0.0;
        const double surfaceGeopotentialJoulesPerKilogram = gravity * (bedrockMeters + fluidDepthMeters);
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

        const double lowerKineticEnergy = computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            lowerMass, lowerMomentumX, lowerMomentumY, lowerMomentumZ
        );
        const double upperKineticEnergy = computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            upperMass, upperMomentumX, upperMomentumY, upperMomentumZ
        );
        const double lowerWindSpeed = (lowerMass > 0.0)
            ? (std::sqrt(lowerMomentumX * lowerMomentumX + lowerMomentumY * lowerMomentumY +
                         lowerMomentumZ * lowerMomentumZ) /
               std::max(lowerMass, minimumMassDivisor))
            : 0.0;
        const double upperWindSpeed = (upperMass > 0.0)
            ? (std::sqrt(upperMomentumX * upperMomentumX + upperMomentumY * upperMomentumY +
                         upperMomentumZ * upperMomentumZ) /
               std::max(upperMass, minimumMassDivisor))
            : 0.0;

        totalLowerMassKilograms += cellArea * lowerMass;
        totalUpperMassKilograms += cellArea * upperMass;
        totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        totalAtmosphereKineticEnergyJoules += cellArea * (lowerKineticEnergy + upperKineticEnergy);
        totalAtmosphereSurfaceGeopotentialEnergyJoules +=
            cellArea * (lowerMass + upperMass) * surfaceGeopotentialJoulesPerKilogram;
        maximumLowerWindSpeedMetersPerSecond = std::max(maximumLowerWindSpeedMetersPerSecond, lowerWindSpeed);
        maximumUpperWindSpeedMetersPerSecond = std::max(maximumUpperWindSpeedMetersPerSecond, upperWindSpeed);
        totalOutgassedMassKilograms += cellArea * outgassedMass;
        totalOutgassedEnergyJoules += cellArea * outgassedEnergy;
        totalOutgassedSurfaceGeopotentialEnergyJoules += cellArea * outgassedSurfaceGeopotential;
        totalSurfaceGeopotentialWorkJoules += cellArea * surfaceGeopotentialWork;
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
    diagnostics.totalAtmosphereKineticEnergyJoules = totalAtmosphereKineticEnergyJoules;
    diagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules = totalAtmosphereSurfaceGeopotentialEnergyJoules;
    diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = totalOutgassedSurfaceGeopotentialEnergyJoules;
    diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules = totalSurfaceGeopotentialWorkJoules;
    diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond = maximumLowerWindSpeedMetersPerSecond;
    diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond = maximumUpperWindSpeedMetersPerSecond;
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

    populatePlanetAtmosphereTracerDiagnostics(grid, configuration, state, diagnostics);
}

} // namespace derivean::simulation::planet
