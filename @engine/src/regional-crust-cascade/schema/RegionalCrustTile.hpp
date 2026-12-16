#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Solved Phase-5-ready physical state grid for one world-fixed Stage A (256 m) or Stage B (16 m) cube-sphere tile.
// All fields live in structure-of-arrays layout across 304 x 304 cells (256 core + 24 deterministic overlap halo).
struct RegionalCrustTile {
    RegionalCrustTileKey key{};
    std::uint32_t coreSideCells = regionalTileCoreSideCells;
    std::uint32_t haloCells = regionalTileHaloCells;
    std::uint32_t totalSideCells = regionalTileTotalSideCells;
    std::uint32_t faceGridResolution = 0U;
    double planetRadiusMeters = 0.0;
    bool isTriviallyFlat = false;
    bool hasAnyEjecta = false;
    bool hasActiveFluidConduit = false;
    float minimumElevationMeters = 0.0f;
    float maximumElevationMeters = 0.0f;

    // Core dry continuum state (directly consumed by rendering, collision, fluid bed, and Phase 5
    // hydrology/weathering).
    std::vector<float> elevationMeters;
    std::vector<float> rockDamage;
    std::vector<float> talusThicknessMeters;
    std::vector<float> exhumationDepthMeters;
    std::vector<float> caprockCompetence;
    std::vector<float> ejectaOpacity;
    std::vector<float> ejectaExhumationDepthMeters;
    // Empty unless hasActiveFluidConduit == true (exact Stefan-Boltzmann localized radiant skin temperature [K]).
    std::vector<float> radiantTemperatureOverrideKelvin;

    // Stage A stress-tensor orientation & fluid state inherited cleanly by child Stage B tiles (empty on Stage B).
    std::vector<float> principalAxisU;
    std::vector<float> principalAxisV;
    std::vector<float> principalAnisotropy;
    std::vector<float> tectonicConvergence;
    std::vector<float> emplacedFluidThicknessMeters;
};

// Point-sampled physical output interpolated smoothly from a solved Stage A or Stage B tile.
struct RegionalCrustTileSample {
    double elevationMeters = 0.0;
    float rockDamage = 0.0f;
    float talusThicknessMeters = 0.0f;
    float exhumationDepthMeters = 0.0f;
    float caprockCompetence = 0.75f;
    float ejectaOpacity = 0.0f;
    float ejectaExhumationDepthMeters = 0.0f;
    float radiantTemperatureOverrideKelvin = 0.0f;
    bool valid = false;
    bool isTriviallyFlat = false;
};

} // namespace derivean::engine::regionalCrustCascade
