#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <cstddef>

namespace derivean::application::freeSurfaceLab {

// Bench geometry for a long, shallow disturbance. The 48 m test track resolves the initial 24 m disturbance across eight cells.
inline constexpr std::size_t channelCellCount = 16;
inline constexpr simulation::freeSurfaceChannel::FreeSurfaceChannelGeometry channelGeometry{
    .cellLengthMeters = 3.0,
    .widthMeters = 8.0,
    .referenceDepthMeters = 2.0,
    .densityKilogramsPerCubicMeter = simulation::thermalSphere::referenceThermalSphere.densityKilogramsPerCubicMeter,
    .gravityMetersPerSecondSquared = simulation::postImpact::surfaceGravityMetersPerSecondSquared,
};
inline constexpr double channelHalfLengthMeters = 0.5 * channelCellCount * channelGeometry.cellLengthMeters;
inline constexpr double channelHalfWidthMeters = 0.5 * channelGeometry.widthMeters;
inline constexpr double crestDisplacementMeters = 0.1 * channelGeometry.referenceDepthMeters;
inline constexpr double crestHalfWidthMeters = 6.0 * channelGeometry.referenceDepthMeters;
inline constexpr simulation::coolingChannel::CoolingChannelMaterial channelMaterial{
    .phase = simulation::phaseChange::dryPeridotitePhaseChange,
    .specificHeatCapacityJoulesPerKilogramKelvin = simulation::thermalSphere::referenceThermalSphere.specificHeatCapacityJoulesPerKilogramKelvin,
    .emissivity = simulation::thermalSphere::referenceThermalSphere.emissivity,
};
inline constexpr simulation::conductiveLayerColumn::ConductiveColumnProperties columnProperties{
    .material = channelMaterial,
    .conductivityWattsPerMeterKelvin = simulation::thermalSphere::referenceThermalSphere.thermalConductivityWattsPerMeterKelvin,
    .densityKilogramsPerCubicMeter = channelGeometry.densityKilogramsPerCubicMeter,
    .areaSquareMeters = channelGeometry.cellLengthMeters * channelGeometry.widthMeters,
};
inline constexpr double channelMassPerMeter =
    columnProperties.densityKilogramsPerCubicMeter * columnProperties.areaSquareMeters;
inline constexpr double simulationStepSeconds = 1.0 / 120.0;

} // namespace derivean::application::freeSurfaceLab
