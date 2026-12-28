#include "planet-view/fn/PlanetView.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-view/fn/ApplyLiveSurfaceFlowToReading.hpp"
#include "planet-view/fn/BuildSurfaceCausalAttribution.hpp"
#include "planet-view/fn/InternalPlanetViewHelpers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::planetView {
namespace {

[[nodiscard]] double computeRadialGravityMetersPerSecondSquared(const simulation::planetColumns::PlanetColumns& columns,
                                                                double radiusMeters) noexcept {
    constexpr double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double referenceRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double coreRadius = std::max(columns.core.radiusMeters, 1.0);
    if (radiusMeters <= 1.0e-6) {
        return 0.0;
    }
    if (radiusMeters >= referenceRadius) {
        return gravitationalConstant * columns.parameters.totalMassKilograms / (radiusMeters * radiusMeters);
    }
    if (radiusMeters <= coreRadius) {
        const double fraction = radiusMeters / coreRadius;
        return gravitationalConstant * columns.core.massKilograms * fraction / (coreRadius * coreRadius);
    }
    const double mantleVolumeFraction =
        (radiusMeters * radiusMeters * radiusMeters - coreRadius * coreRadius * coreRadius) /
        std::max(referenceRadius * referenceRadius * referenceRadius - coreRadius * coreRadius * coreRadius, 1.0);
    const double silicateMass = columns.parameters.totalMassKilograms - columns.core.massKilograms;
    const double enclosedMass = columns.core.massKilograms + silicateMass * std::clamp(mantleVolumeFraction, 0.0, 1.0);
    return gravitationalConstant * enclosedMass / (radiusMeters * radiusMeters);
}

} // namespace

namespace detail {

double authoritativeSurfaceRadiusMeters(const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection,
                                        std::uint32_t fallbackColumnIndex, bool includeFullProcessRelief,
                                        const surfaceExplorer::SurfaceRelief* liveSurfaceRelief) noexcept {
    const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(snapshot, unitDirection,
                                                                        includeFullProcessRelief, liveSurfaceRelief);
    if (datum.usesCrustalSurface && datum.surfaceRadiusMeters > 1.0) {
        return datum.surfaceRadiusMeters;
    }
    const auto* columns = snapshot.columns();
    return columns != nullptr ? std::max(1.0, columns->parameters.referenceRadiusMeters +
                                                  columns->elevationMeters[fallbackColumnIndex])
                              : 1.0;
}

} // namespace detail

Reading inspectPosition(const planetRun::Snapshot& snapshot, const core::Vector3Double& positionMeters,
                        bool includeFullSurfaceAttribution, core::WorkQueue* workQueue,
                        const surfaceExplorer::SurfaceRelief* liveSurfaceRelief) {
    Reading reading{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return reading;
    }

    const double radiusMeters = core::computeVectorLength(positionMeters);
    const core::Vector3Double unitDirection = radiusMeters > 1.0e-9
                                                  ? core::scaleVector(positionMeters, 1.0 / radiusMeters)
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    // Keep authoritative relief alive across datum sampling and causal attribution without pinning it globally.
    const auto cachedRelief = (includeFullSurfaceAttribution || liveSurfaceRelief != nullptr)
                                  ? surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, workQueue)
                                  : nullptr;
    const double surfaceRadius = detail::authoritativeSurfaceRadiusMeters(
        snapshot, unitDirection, columnIndex, includeFullSurfaceAttribution, liveSurfaceRelief);
    const detail::LiveSurfaceFlowReadingOverlay liveFlowOverlay =
        detail::evaluateLiveSurfaceFlowReadingOverlay(snapshot, unitDirection, cachedRelief.get(), liveSurfaceRelief);
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ});

    reading.positionMeters = positionMeters;
    reading.unitDirection = unitDirection;
    reading.columnIndex = columnIndex;
    reading.cellIndex = columnIndex;
    reading.latitudeDegrees = geographic.latitudeDegrees;
    reading.longitudeDegrees = geographic.longitudeDegrees;
    reading.radiusMeters = radiusMeters;
    reading.surfaceRadiusMeters = surfaceRadius;
    reading.signedHeightMeters = radiusMeters - columns->parameters.referenceRadiusMeters;
    reading.depthBelowSurfaceMeters = std::max(0.0, surfaceRadius - radiusMeters);
    reading.occupied = (radiusMeters <= surfaceRadius);
    reading.isCentralCore = reading.occupied && (radiusMeters <= columns->core.radiusMeters);

    const double gravityMagnitude = computeRadialGravityMetersPerSecondSquared(*columns, radiusMeters);
    reading.gravityMetersPerSecondSquared = gravityMagnitude;
    reading.gravityAccelerationMetersPerSecondSquared = core::scaleVector(unitDirection, -gravityMagnitude);
    if (!reading.occupied) {
        return reading;
    }

    using namespace simulation::planetColumns;
    using namespace simulation::thermodynamics;
    const ColumnCrustBulkProperties crustProperties = computeColumnCrustBulkProperties(*columns, columnIndex);
    const double crustThickness = crustProperties.totalThicknessMeters;
    const double surfaceGravity = columns->parameters.surfaceGravityMetersPerSecondSquared;

    const double referenceAtmosphericPressurePascals =
        columns->parameters.enableAtmosphere ? std::max(0.0, columns->atmosphere.surfacePressurePascals) : 0.0;
    const double atmosphericScaleHeightMeters = std::max(columns->atmosphere.scaleHeightMeters, 1000.0);
    const double localSurfaceAtmosphericPressurePascals =
        referenceAtmosphericPressurePascals > 0.0
            ? (referenceAtmosphericPressurePascals *
               std::exp(std::clamp(-columns->elevationMeters[columnIndex] / atmosphericScaleHeightMeters, -20.0, 20.0)))
            : 0.0;

    if (reading.isCentralCore) {
        reading.cellIndex = 0U;
        reading.layerIndex = 0U;
        reading.temperatureKelvin = columns->core.temperatureKelvin;
        reading.densityKilogramsPerCubicMeter = meanCompressedCoreDensityKilogramsPerCubicMeter;
        reading.pressurePascals = localSurfaceAtmosphericPressurePascals +
                                  meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity *
                                      std::max(0.0, surfaceRadius - columns->core.radiusMeters) +
                                  meanCompressedCoreDensityKilogramsPerCubicMeter * surfaceGravity *
                                      std::max(0.0, columns->core.radiusMeters - radiusMeters);
        reading.massKilograms = columns->core.massKilograms;
        reading.volumeCubicMeters = columns->core.massKilograms / meanCompressedCoreDensityKilogramsPerCubicMeter;
        reading.ironMassFraction = 1.0;
        reading.components.push_back(
            {ironComponent, columns->core.massKilograms, 0.0, reading.volumeCubicMeters, 0.0,
             columns->core.specificHeatCapacityJoulesPerKilogramKelvin * columns->core.temperatureKelvin});
    } else if (reading.depthBelowSurfaceMeters <= std::max(crustThickness, 1.0)) {
        reading.layerIndex = 2U;
        const double basaltMass = columns->basaltMassKilograms[columnIndex];
        const double felsicMass = columns->felsicMassKilograms[columnIndex];
        const double surfaceIronMass = columns->surfaceIronMassKilograms[columnIndex];
        const double crustMass = basaltMass + felsicMass + surfaceIronMass;
        const bool isOuterSkin = reading.depthBelowSurfaceMeters <= 1.0e-3;
        double liquidFraction = isOuterSkin
                                    ? surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(*columns, columnIndex)
                                    : std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
        reading.temperatureKelvin =
            isOuterSkin ? columns->surfaceTemperatureKelvin[columnIndex] : columns->crustTemperatureKelvin[columnIndex];
        if (isOuterSkin) {
            if (liveFlowOverlay.overlayAppliedAtDirection) {
                reading.temperatureKelvin = liveFlowOverlay.skinTemperatureKelvin;
                if (liveFlowOverlay.isNonWaterFlow) {
                    liquidFraction = liveFlowOverlay.liquidMassFraction;
                }
            } else if (liveFlowOverlay.ambientSkinAdjusted) {
                reading.temperatureKelvin = liveFlowOverlay.skinTemperatureKelvin;
            }
        }
        const double totalVolume = crustProperties.totalVolumeCubicMeters;
        reading.densityKilogramsPerCubicMeter = crustProperties.bulkDensityKilogramsPerCubicMeter;
        reading.pressurePascals = localSurfaceAtmosphericPressurePascals + reading.densityKilogramsPerCubicMeter *
                                                                               surfaceGravity *
                                                                               reading.depthBelowSurfaceMeters;
        reading.massKilograms = crustMass;
        reading.volumeCubicMeters = totalVolume;
        reading.ironMassFraction = crustProperties.ironMassFraction;
        reading.silicateMassFraction = 1.0 - reading.ironMassFraction;
        reading.liquidMassFraction = crustMass > 0.0 ? liquidFraction : 0.0;
        if (basaltMass > 0.0) {
            reading.components.push_back(
                {basaltComponent, basaltMass * (1.0 - liquidFraction), basaltMass * liquidFraction,
                 (basaltMass * (1.0 - liquidFraction)) / referenceBasaltDensityKilogramsPerCubicMeter,
                 (basaltMass * liquidFraction) / referenceBasaltDensityKilogramsPerCubicMeter,
                 basaltSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * basaltLatentHeatOfFusionJoulesPerKilogram});
        }
        if (felsicMass > 0.0) {
            reading.components.push_back(
                {felsicComponent, felsicMass * (1.0 - liquidFraction), felsicMass * liquidFraction,
                 (felsicMass * (1.0 - liquidFraction)) / referenceFelsicDensityKilogramsPerCubicMeter,
                 (felsicMass * liquidFraction) / referenceFelsicDensityKilogramsPerCubicMeter,
                 felsicSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * felsicLatentHeatOfFusionJoulesPerKilogram});
        }
        if (surfaceIronMass > 0.0) {
            reading.components.push_back(
                {ironComponent, surfaceIronMass * (1.0 - liquidFraction), surfaceIronMass * liquidFraction,
                 (surfaceIronMass * (1.0 - liquidFraction)) / referenceIronDensityKilogramsPerCubicMeter,
                 (surfaceIronMass * liquidFraction) / referenceIronDensityKilogramsPerCubicMeter,
                 coreSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * ironEquationOfState.latentHeatOfFusionJoulesPerKilogram});
        }
    } else {
        reading.layerIndex = 1U;
        const double mantleMass = columns->mantleMassKilograms[columnIndex];
        const double mantleSpecificEnthalpy =
            mantleMass > 0.0 ? (columns->mantleInternalEnergyJoules[columnIndex] / mantleMass) : 0.0;
        const MantleThermalState mantleThermalState = invertMantleSpecificEnthalpy(mantleSpecificEnthalpy);
        const double mantleLiquidFraction = mantleMass > 0.0 ? mantleThermalState.liquidFraction : 0.0;
        reading.temperatureKelvin =
            mantleMass > 0.0 ? mantleThermalState.temperatureKelvin : columns->mantleTemperatureKelvin[columnIndex];
        reading.densityKilogramsPerCubicMeter = meanCompressedSilicateDensityKilogramsPerCubicMeter;
        reading.pressurePascals =
            localSurfaceAtmosphericPressurePascals +
            meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity * reading.depthBelowSurfaceMeters;
        reading.massKilograms = mantleMass;
        reading.volumeCubicMeters = mantleMass / meanCompressedSilicateDensityKilogramsPerCubicMeter;
        reading.silicateMassFraction = 1.0;
        reading.liquidMassFraction = mantleLiquidFraction;
        const double solidMantleMass = mantleMass * (1.0 - mantleLiquidFraction);
        const double liquidMantleMass = mantleMass * mantleLiquidFraction;
        const double solidMantleVolume = reading.volumeCubicMeters * (1.0 - mantleLiquidFraction);
        const double liquidMantleVolume = reading.volumeCubicMeters * mantleLiquidFraction;
        reading.components.push_back({forsteriteComponent, solidMantleMass, liquidMantleMass, solidMantleVolume,
                                      liquidMantleVolume, mantleSpecificEnthalpy});
    }
    if (!reading.isCentralCore && includeFullSurfaceAttribution) {
        reading.surfaceAttribution = buildSurfaceCausalAttribution(snapshot, unitDirection, workQueue);
        if (reading.surfaceAttribution && liveFlowOverlay.overlayAppliedAtDirection) {
            detail::applyLiveSurfaceFlowOverlayToAttribution(liveFlowOverlay, *reading.surfaceAttribution);
        }
    }
    return reading;
}

} // namespace derivean::engine::planetView
