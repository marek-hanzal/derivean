#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "surface-relief/schema/DiagnosticSurfaceLayerData.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <string>

namespace derivean::engine::surfaceExplorer {

enum class ScalarDiagnosticPalette : std::uint8_t {
    Thermal = 0,
    Mineral = 1,
    Pressure = 2,
    Liquid = 3,
    HypsometricElevation = 4,
    StrainAndDamage = 5,
    BasaltCrust = 6,
    FelsicCrust = 7,
    LithosphereThickness = 8,
    CratonicKeel = 9,
    SlabPull = 10,
};

[[nodiscard]] DiagnosticSurfaceLayerData buildScalarDiagnosticLayer(std::string label, std::string unit,
                                                                    std::span<const double> values,
                                                                    ScalarDiagnosticPalette palette);

// Perceptual hypsometric elevation map directly from authoritative orbital elevations (L_surface + macro craters).
[[nodiscard]] DiagnosticSurfaceLayerData buildElevationDiagnosticLayer(std::span<const double> elevationsMeters);

// Horizontal crustal motion map encoding motion azimuth as a perceptually uniform OKLab cyclic hue modulated by speed
// magnitude in centimeters per year (static regions remain dark neutral slate; coherent moving blocks glow vividly).
[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalMotionDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Dark-background luminous strain-rate & brittle-damage map highlighting active faults, rifts, and shear sutures as
// high-contrast glowing veins across both the 3D globe and 2:1 flat map.
[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Authoritative outgoing radiative & surface-fluid thermal flux [W/m^2] with adaptive logarithmic contrast across
// multi-decade Stage 1 magma-ocean cooling and Stage 2-6 volcanic hotspots.
[[nodiscard]] DiagnosticSurfaceLayerData buildHeatFluxDiagnosticLayer(
    std::span<const double> surfaceHeatFluxWattsPerSquareMeter);

// Stage 3 primary mafic lower-crust thickness [km] directly from authoritative layerThicknessMeters[1].
[[nodiscard]] DiagnosticSurfaceLayerData buildLowerCrustBasaltDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 5 differentiated felsic upper-crust thickness [km] directly from authoritative layerThicknessMeters[2].
[[nodiscard]] DiagnosticSurfaceLayerData buildUpperCrustFelsicDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 4 conductive thermal boundary-layer lithosphere thickness [km] from thermalLithosphereThicknessMeters.
[[nodiscard]] DiagnosticSurfaceLayerData buildThermalLithosphereDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 4 persistent strain-weakening plastic damage D in [0, 1] isolating active plate boundaries and shear zones.
[[nodiscard]] DiagnosticSurfaceLayerData buildPlasticDamageDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 5 conserved depleted harzburgite cratonic mantle keel thickness [km].
[[nodiscard]] DiagnosticSurfaceLayerData buildCratonicKeelDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 4/5 trench-localized negative-buoyancy subducted slab load [t/m^2].
[[nodiscard]] DiagnosticSurfaceLayerData buildSlabPullDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Stage 2+ authoritative 3D upper-mantle horizontal convection velocity map [cm/yr] interpolated pole-safely from
// L_mantle columns onto L_surface via MantleToSurfaceGridMapping (identically 0.0 on Stage 0/1; zero fabrication).
[[nodiscard]] DiagnosticSurfaceLayerData buildMantleFlowDiagnosticLayer(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface);

} // namespace derivean::engine::surfaceExplorer
