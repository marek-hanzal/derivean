#include "planet/atmosphere/fn/ComputeAtmospherePressureContrastBound.hpp"

#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/ComputeAtmosphereEdgeContrastRatios.hpp"
#include "planet/atmosphere/type/AtmosphereContrastColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::planet {

namespace {

double readNonNegativeScalar(const std::vector<double>& values, std::size_t cellIndex) noexcept {
    return (cellIndex < values.size()) ? std::max(values[cellIndex], 0.0) : 0.0;
}

} // namespace

double computeAtmosphereRiemannRarefactionVelocityBound(
    double minimumReferencedPressure,
    double maximumReferencedPressure,
    double acousticSpeedMetersPerSecond,
    double adiabaticIndexGamma
) noexcept {
    if (maximumReferencedPressure <= 0.0 || acousticSpeedMetersPerSecond <= 0.0 || adiabaticIndexGamma <= 1.001) {
        return 0.0;
    }
    const double pressureRatio = std::clamp(minimumReferencedPressure / maximumReferencedPressure, 0.0, 1.0);
    const double rarefactionExponent = (adiabaticIndexGamma - 1.0) / (2.0 * adiabaticIndexGamma);
    const double pressureContrastFactor = std::max(0.0, 1.0 - std::pow(pressureRatio, rarefactionExponent));
    return (2.0 / (adiabaticIndexGamma - 1.0)) * acousticSpeedMetersPerSecond * pressureContrastFactor;
}

double computeAtmospherePerLayerRiemannExpansionBound(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double lowerScaleTemperatureKelvin,
    double upperScaleTemperatureKelvin,
    double referenceAcousticSpeedMetersPerSecond,
    double lowerPeakAcousticSpeedMetersPerSecond,
    double upperPeakAcousticSpeedMetersPerSecond,
    bool& hasAnyAtmosphericMassOut
) noexcept {
    const auto& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);
    const double specificHeatCapacity =
        std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0);
    const double specificGasConstant =
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);
    const double gpuGravity =
        static_cast<double>(static_cast<float>(std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0)));
    const double gpuSpecificGasConstant = static_cast<double>(static_cast<float>(specificGasConstant));
    const double referenceDatumGeopotential = gpuGravity * configuration.referenceFluidDepthMeters;

    const std::size_t cellCount = grid.totalCellCount;
    std::vector<AtmosphereContrastColumn> columns(cellCount);

    double minimumTotalReferencedPressure = std::numeric_limits<double>::max();
    double maximumTotalReferencedPressure = 0.0;
    double minimumBarotropicUpperPressure = std::numeric_limits<double>::max();
    double maximumBarotropicUpperPressure = 0.0;
    double minimumIsobaricUpperPressure = std::numeric_limits<double>::max();
    double maximumIsobaricUpperPressure = 0.0;
    double maximumSurfaceGeopotential = std::numeric_limits<double>::lowest();
    double maximumInterfaceGeopotential = std::numeric_limits<double>::lowest();
    bool hasAnyUpperInterface = false;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerMass = readNonNegativeScalar(state.atmosphereLowerLayerMassKilogramsPerSquareMeter, cellIndex);
        const double upperMass = readNonNegativeScalar(state.atmosphereUpperLayerMassKilogramsPerSquareMeter, cellIndex);
        const double pendingMass =
            readNonNegativeScalar(state.atmospherePendingOutgassingMassKilogramsPerSquareMeter, cellIndex);
        const double pendingEnthalpy =
            readNonNegativeScalar(state.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter, cellIndex);
        const double lowerTemperature = readNonNegativeScalar(state.atmosphereLowerLayerTemperatureKelvin, cellIndex);
        const double upperTemperature = readNonNegativeScalar(state.atmosphereUpperLayerTemperatureKelvin, cellIndex);
        const double outgassingTemperature = (pendingMass > 0.0 && specificHeatCapacity > 0.0)
            ? std::clamp(pendingEnthalpy / (pendingMass * specificHeatCapacity), minimumTemperature, maximumTemperature)
            : 0.0;
        const double postLowerMass = lowerMass + pendingMass;
        const double postTotalMass = postLowerMass + upperMass;
        const double postLowerTemperature = (postLowerMass > 0.0)
            ? std::clamp(
                  (lowerMass * lowerTemperature + pendingMass * outgassingTemperature) / postLowerMass,
                  minimumTemperature,
                  maximumTemperature
              )
            : 0.0;
        const double clampedUpperTemperature =
            (upperMass > 0.0) ? std::clamp(upperTemperature, minimumTemperature, maximumTemperature) : 0.0;
        const double columnTemperature = (postTotalMass > 0.0)
            ? ((postLowerMass * postLowerTemperature + upperMass * clampedUpperTemperature) / postTotalMass)
            : 0.0;
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex])) : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0) : 0.0;
        const double surfaceGeopotential = gpuGravity * (bedrockMeters + fluidDepthMeters);
        const double interfaceThickness = (postLowerMass > 0.0 && upperMass > 1.0e-12 && gpuSpecificGasConstant > 0.0)
            ? (gpuSpecificGasConstant * postLowerTemperature * std::log1p(postLowerMass / upperMass))
            : 0.0;
        const double interfaceGeopotential = surfaceGeopotential + interfaceThickness;

        columns[cellIndex] = AtmosphereContrastColumn{
            postLowerMass, upperMass, postTotalMass, postLowerTemperature, clampedUpperTemperature,
            columnTemperature, surfaceGeopotential, interfaceGeopotential,
        };
        maximumSurfaceGeopotential = std::max(maximumSurfaceGeopotential, surfaceGeopotential);
        if (upperMass > 1.0e-12) {
            maximumInterfaceGeopotential = std::max(maximumInterfaceGeopotential, interfaceGeopotential);
            hasAnyUpperInterface = true;
        }

        const double surfaceGeopotentialOffset = surfaceGeopotential - referenceDatumGeopotential;
        double totalReferencedPressure = 0.0;
        double barotropicUpperPressure = 0.0;
        double isobaricUpperPressure = 0.0;
        if (postTotalMass > 0.0 && gpuSpecificGasConstant > 0.0) {
            const double columnScaleTemperature =
                (postLowerMass > 0.0) ? lowerScaleTemperatureKelvin : upperScaleTemperatureKelvin;
            const double totalFactor = std::exp(std::clamp(
                surfaceGeopotentialOffset / (gpuSpecificGasConstant * columnScaleTemperature), -60.0, 60.0
            ));
            totalReferencedPressure = postTotalMass * gpuSpecificGasConstant * columnTemperature * totalFactor;
        }
        if (upperMass > 0.0 && gpuSpecificGasConstant > 0.0) {
            const double upperBarotropicFactor = std::exp(std::clamp(
                surfaceGeopotentialOffset / (gpuSpecificGasConstant * upperScaleTemperatureKelvin), -60.0, 60.0
            ));
            isobaricUpperPressure = upperMass * gpuSpecificGasConstant * clampedUpperTemperature;
            barotropicUpperPressure = isobaricUpperPressure * upperBarotropicFactor;
        }
        minimumTotalReferencedPressure = std::min(minimumTotalReferencedPressure, totalReferencedPressure);
        maximumTotalReferencedPressure = std::max(maximumTotalReferencedPressure, totalReferencedPressure);
        minimumBarotropicUpperPressure = std::min(minimumBarotropicUpperPressure, barotropicUpperPressure);
        maximumBarotropicUpperPressure = std::max(maximumBarotropicUpperPressure, barotropicUpperPressure);
        minimumIsobaricUpperPressure = std::min(minimumIsobaricUpperPressure, isobaricUpperPressure);
        maximumIsobaricUpperPressure = std::max(maximumIsobaricUpperPressure, isobaricUpperPressure);
    }

    // Global Audusse et al. (2004) hydrostatic slab reconstruction at (max Phi_s, max Phi_12) plus
    // non-topographic baroclinic upper-layer contrast (max of barotropic and horizontal-interface ratios).
    double minimumGlobalLowerPressure = std::numeric_limits<double>::max();
    double maximumGlobalLowerPressure = 0.0;
    double minimumGlobalUpperPressure = std::numeric_limits<double>::max();
    double maximumGlobalUpperPressure = 0.0;
    for (const auto& column : columns) {
        const double lowerWeight = computeAtmosphereHydrostaticDecayWeight(
            maximumSurfaceGeopotential - column.surfaceGeopotentialJoulesPerKilogram,
            gpuSpecificGasConstant, lowerScaleTemperatureKelvin
        );
        const double totalReconstructed = column.totalMassKilogramsPerSquareMeter * lowerWeight;
        const double upperWeight = (hasAnyUpperInterface && column.upperMassKilogramsPerSquareMeter > 1.0e-12)
            ? computeAtmosphereHydrostaticDecayWeight(
                  maximumInterfaceGeopotential - column.interfaceGeopotentialJoulesPerKilogram,
                  gpuSpecificGasConstant, upperScaleTemperatureKelvin
              )
            : 0.0;
        const double upperReconstructed = column.upperMassKilogramsPerSquareMeter * upperWeight;
        const double lowerReconstructed = (column.lowerMassKilogramsPerSquareMeter > 0.0)
            ? std::min(
                  column.lowerMassKilogramsPerSquareMeter * lowerWeight,
                  std::max(0.0, totalReconstructed - upperReconstructed)
              )
            : 0.0;
        const double lowerPressure = lowerReconstructed * gpuSpecificGasConstant * column.lowerTemperatureKelvin;
        const double upperPressure = upperReconstructed * gpuSpecificGasConstant * column.upperTemperatureKelvin;
        minimumGlobalLowerPressure = std::min(minimumGlobalLowerPressure, lowerPressure);
        maximumGlobalLowerPressure = std::max(maximumGlobalLowerPressure, lowerPressure);
        minimumGlobalUpperPressure = std::min(minimumGlobalUpperPressure, upperPressure);
        maximumGlobalUpperPressure = std::max(maximumGlobalUpperPressure, upperPressure);
    }

    const AtmosphereEdgeContrastRatios edgeRatios = computeAtmosphereEdgeHydrostaticContrastRatios(
        grid, columns, gpuSpecificGasConstant, minimumTemperature
    );
    const double upperBaroclinicRatio = (maximumBarotropicUpperPressure > 0.0 && maximumIsobaricUpperPressure > 0.0)
        ? std::max(
              std::clamp(minimumBarotropicUpperPressure / maximumBarotropicUpperPressure, 0.0, 1.0),
              std::clamp(minimumIsobaricUpperPressure / maximumIsobaricUpperPressure, 0.0, 1.0)
          )
        : 1.0;

    hasAnyAtmosphericMassOut = (maximumTotalReferencedPressure > 0.0);
    return std::max({
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumTotalReferencedPressure, maximumTotalReferencedPressure, referenceAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumGlobalLowerPressure, maximumGlobalLowerPressure, lowerPeakAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumGlobalUpperPressure, maximumGlobalUpperPressure, upperPeakAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            upperBaroclinicRatio, 1.0, upperPeakAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            edgeRatios.minimumTotalPressureRatio, 1.0, referenceAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            edgeRatios.minimumLowerPressureRatio, 1.0, lowerPeakAcousticSpeedMetersPerSecond, gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            edgeRatios.minimumUpperPressureRatio, 1.0, upperPeakAcousticSpeedMetersPerSecond, gamma
        ),
    });
}

} // namespace derivean::simulation::planet
