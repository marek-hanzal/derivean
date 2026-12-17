#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Solved physical state grid for one world-fixed Stage A (256 m), Stage B (16 m), or Stage C (2.0 m) cube-sphere tile.
// All fields live in structure-of-arrays layout across 304 x 304 cells (256 core + 24 deterministic overlap halo).
// Solid topography splits strictly conservatively into cohesive intactElevationMeters (held to Culmann/Hoek-Brown
// critical height, never diffused by Roering) + cohesionless granularThicknessMeters (transported by Roering at 34 deg)
// plus active mobile emplacedFluidThicknessMeters when present: elevationMeters == intact + granular + mobileFluid.
struct RegionalCrustTile {
    RegionalCrustTileKey key{};
    std::uint32_t coreSideCells = regionalTileCoreSideCells;
    std::uint32_t haloCells = regionalTileHaloCells;
    std::uint32_t totalSideCells = regionalTileTotalSideCells;
    std::uint32_t faceGridResolution = 0U;
    double planetRadiusMeters = 0.0;
    bool isTriviallyFlat = false;
    bool hasAnyEjecta = false;
    bool hasImpactBreccia = false;
    bool hasActiveFluidConduit = false;
    bool hasQuenchedCrust = false;
    bool hasMobileFluid = false;
    bool hasOverhangCavities = false;
    float minimumElevationMeters = 0.0f;
    float maximumElevationMeters = 0.0f;
    // Exact shared tile core-corner metadata (u0v0, u1v0, u0v1, u1v1) for zero-seam Stage C sub-2m outcrop physics.
    std::array<float, 4U> cornerImpactFluencePerSquareKilometer{};
    std::array<float, 4U> cornerThermalContractionRatio{};
    std::array<std::uint32_t, 4U> cornerSurfaceGenerationId{};
    std::array<float, 4U> cornerRockCohesionPascals{};
    std::uint64_t outcropRandomSeed = 0U;

    // Core two-layer conserved dry continuum state (directly consumed by rendering, collision, fluid bed, and
    // hydrology).
    std::vector<float> elevationMeters;
    std::vector<float> intactElevationMeters;
    std::vector<float> granularThicknessMeters;
    std::vector<float> rockDamage;
    // Empty unless hasImpactBreccia == true (impact crater wall/floor breccia weakening kept strictly separate from
    // tectonic rockDamage so craters weaken for dry talus collapse without triggering tectonic scarp/overhang
    // amplification).
    std::vector<float> impactBrecciaDamage;
    std::vector<float> exhumationDepthMeters;
    std::vector<float> caprockCompetence;
    std::vector<float> ejectaOpacity;
    std::vector<float> ejectaExhumationDepthMeters;
    // Empty unless hasQuenchedCrust == true (dark quenched glassy/basaltic solidified fluid banks/levees in [0, 1]).
    std::vector<float> quenchedCrustFraction;
    // Empty unless hasActiveFluidConduit == true (exact Stefan-Boltzmann localized radiant skin temperature [K]).
    std::vector<float> radiantTemperatureOverrideKelvin;
    // Empty unless hasOverhangCavities == true (Stage C 2.0 m anchored intact bedrock fault overhangs & fissures).
    // Non-cavity cells hold overhangCeilingElevationMeters <= overhangFloorElevationMeters (0.0f / 0.0f).
    std::vector<float> overhangFloorElevationMeters;
    std::vector<float> overhangCeilingElevationMeters;
    std::vector<float> overhangRoofElevationMeters;

    // Stress-tensor orientation & active mobile fluid state inherited cleanly across Stage A -> Stage B -> Stage C.
    std::vector<float> principalAxisU;
    std::vector<float> principalAxisV;
    std::vector<float> principalAnisotropy;
    std::vector<float> tectonicConvergence;
    std::vector<float> emplacedFluidThicknessMeters;
};

// Point-sampled physical output interpolated cleanly from a solved Stage A, Stage B, or Stage C tile.
struct RegionalCrustTileSample {
    double elevationMeters = 0.0;
    float rockDamage = 0.0f;
    float impactBrecciaDamage = 0.0f;
    float granularThicknessMeters = 0.0f;
    float exhumationDepthMeters = 0.0f;
    float caprockCompetence = 0.75f;
    float ejectaOpacity = 0.0f;
    float ejectaExhumationDepthMeters = 0.0f;
    float quenchedCrustFraction = 0.0f;
    float mobileFluidThicknessMeters = 0.0f;
    float radiantTemperatureOverrideKelvin = 0.0f;
    float overhangFloorElevationMeters = 0.0f;
    float overhangCeilingElevationMeters = 0.0f;
    float overhangRoofElevationMeters = 0.0f;
    bool hasOverhangGap = false;
    bool valid = false;
    bool isTriviallyFlat = false;
};

} // namespace derivean::engine::regionalCrustCascade
