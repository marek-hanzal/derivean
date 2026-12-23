#pragma once

#include "surface-flow/schema/SurfaceFlowMixtureProperties.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative per-Voronoi-column physical properties extracted strictly from planetSnapshot
// (fields, material, mechanics, tectonicSurface) with zero visual relief or shader mask input.
struct AuthoritativeFlowColumnData {
    surfaceExplorer::SurfaceFlowFluidKind fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    double elevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double surfaceSkinTemperatureKelvin = 0.0;
    double pressurePascals = 0.0;
    double greenhouseBlanketingFactor = 1.0;
    double ironFraction = 0.0;
    double liquidMassFraction = 0.0;
    double availableLiquidDepthMeters = 0.0;
    double shellThicknessMeters = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    double substrateTemperatureKelvin = 0.0;
    double substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    double thermalExpansivityPerKelvin = 0.0;
    glm::dvec3 globalTangentVelocityMetersPerSecond{0.0, 0.0, 0.0};
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    simulation::surfaceFlow::SurfaceFlowMixtureProperties mixture{};
    bool hasAuthoritativePendingSurfaceFluid = false;
    bool valid = false;
};

} // namespace derivean::engine::surfaceFlowPatch
