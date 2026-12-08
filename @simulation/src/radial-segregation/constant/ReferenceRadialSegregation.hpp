#pragma once

#include "radial-segregation/schema/RadialSegregationConfiguration.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"

#include <cstdint>

namespace derivean::simulation::radialSegregation {

inline constexpr RadialSegregationConfiguration referenceRadialSegregation{
    .radiusMeters = thermalSphere::referenceThermalSphere.radiusMeters,
    .dispersedVolumeFraction = 0.13, // Höink, Schmalzl & Hansen (2006), Table 1, magma ocean estimate.
    .shellCount = 128,               // Equal-volume transport cells. Resolution checked in docs/architecture.md.
    .material = {
        .dispersedDensityKilogramsPerCubicMeter = 7'000.0, // Molten iron, Ricard et al. (2009), Table 1.
        .carrierDensityKilogramsPerCubicMeter = thermalSphere::referenceThermalSphere.densityKilogramsPerCubicMeter,
        .carrierDynamicViscosityPascalSeconds = thermalConvection::referenceSilicateConvection.meltDynamicViscosityPascalSeconds,
        .dropletDiameterMeters = 0.01, // Rubie et al. (2003), stable drop diameter estimate.
    },
};

inline constexpr std::uint64_t referenceCompositionSeed = 42;

} // namespace derivean::simulation::radialSegregation
