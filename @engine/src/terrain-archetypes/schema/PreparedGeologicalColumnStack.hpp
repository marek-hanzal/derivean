#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>
#include <utility>

namespace derivean::engine::terrainArchetypes {

// Compact column-hoisted geological profile built once per 2D column and shared across Band A Sparse SDF
// and Band B evaluations with zero heap allocations. Heavy vertical horizon tables live in SharedColumnHorizonProfile
// so all columns sharing identical stratigraphy stay L1-resident.
struct PreparedGeologicalColumnStack {
    const SharedColumnHorizonProfile* horizonProfile = nullptr;
    core::Vector3Double strikeAxisUnit{1.0, 0.0, 0.0};
    core::Vector3Double dipAxisUnit{0.0, 0.0, 1.0};
    core::Vector3Double radialUpUnit{0.0, 1.0, 0.0};
    std::array<core::Vector3Double, 3U> constantDipAxes{{{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
    std::array<core::Vector3Double, 3U> constantStrikeAxes{{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}}};
    std::array<double, 3U> constantDipAxisWeights{{1.0, 0.0, 0.0}};
    core::Vector3Double prevailingWindAxisUnit{1.0, 0.0, 0.0};
    core::Vector3Double windCrossAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = defaultPlanetRadiusMeters;
    double baseMacroElevationMeters = 0.0;
    double localMacroReliefMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t strataSeed = 0U;
    double strataPhasePrimary = 0.0;
    double strataPhaseSecondary = 0.0;
    float fabricAnisotropyStrength = 0.0f;
    float windAnisotropyStrength = 0.0f;
    float effectiveStrainIntensity = 0.0f;
    float signedConvergenceDirection = 1.0f;
    float effectiveBrittleDamage = 0.0f;
    float localSlopeGradient = 0.0f;
    float soilThicknessMeters = 0.0f;
    float poreMoistureFraction = 0.0f;
    float liveWetnessFraction = 0.0f;
    float snowThicknessMeters = 0.0f;
    float glacialErosionDepthMeters = 0.0f;
    float vegetationCoverFactor = 0.0f;
    float surfaceTemperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float erosionExposureIntensity = 0.0f;
    float localSurfaceFluidMask = 0.0f;
    float localSurfaceFluidWetness = 0.0f;
    float localSurfaceDebrisCoverFraction = 0.0f;
    float localCryosphereIceMask = 1.0f;
    float localCryosphereCrevasseStrain = 0.0f;
    float localSoilMantleRetentionFactor = 1.0f;
    float localDifferentialCarvingGate = 1.0f;
    std::uint8_t constantDipAxisCount = 0U;

    [[nodiscard]] std::uint8_t horizonCount() const noexcept {
        return horizonProfile != nullptr ? horizonProfile->horizonCount : 0U;
    }

    [[nodiscard]] bool operator==(const PreparedGeologicalColumnStack& other) const noexcept {
        const bool profilesEqual =
            (horizonProfile == other.horizonProfile) ||
            (horizonProfile != nullptr && other.horizonProfile != nullptr && *horizonProfile == *other.horizonProfile);
        return profilesEqual && strikeAxisUnit == other.strikeAxisUnit && dipAxisUnit == other.dipAxisUnit &&
               radialUpUnit == other.radialUpUnit && constantDipAxes == other.constantDipAxes &&
               constantStrikeAxes == other.constantStrikeAxes &&
               constantDipAxisWeights == other.constantDipAxisWeights &&
               prevailingWindAxisUnit == other.prevailingWindAxisUnit && windCrossAxisUnit == other.windCrossAxisUnit &&
               planetRadiusMeters == other.planetRadiusMeters &&
               baseMacroElevationMeters == other.baseMacroElevationMeters &&
               localMacroReliefMeters == other.localMacroReliefMeters && planetSeed == other.planetSeed &&
               strataSeed == other.strataSeed && strataPhasePrimary == other.strataPhasePrimary &&
               strataPhaseSecondary == other.strataPhaseSecondary &&
               fabricAnisotropyStrength == other.fabricAnisotropyStrength &&
               windAnisotropyStrength == other.windAnisotropyStrength &&
               effectiveStrainIntensity == other.effectiveStrainIntensity &&
               signedConvergenceDirection == other.signedConvergenceDirection &&
               effectiveBrittleDamage == other.effectiveBrittleDamage &&
               localSlopeGradient == other.localSlopeGradient && soilThicknessMeters == other.soilThicknessMeters &&
               poreMoistureFraction == other.poreMoistureFraction && liveWetnessFraction == other.liveWetnessFraction &&
               snowThicknessMeters == other.snowThicknessMeters &&
               glacialErosionDepthMeters == other.glacialErosionDepthMeters &&
               vegetationCoverFactor == other.vegetationCoverFactor &&
               surfaceTemperatureKelvin == other.surfaceTemperatureKelvin &&
               erosionExposureIntensity == other.erosionExposureIntensity &&
               localSurfaceFluidMask == other.localSurfaceFluidMask &&
               localSurfaceFluidWetness == other.localSurfaceFluidWetness &&
               localSurfaceDebrisCoverFraction == other.localSurfaceDebrisCoverFraction &&
               localCryosphereIceMask == other.localCryosphereIceMask &&
               localCryosphereCrevasseStrain == other.localCryosphereCrevasseStrain &&
               localSoilMantleRetentionFactor == other.localSoilMantleRetentionFactor &&
               localDifferentialCarvingGate == other.localDifferentialCarvingGate &&
               constantDipAxisCount == other.constantDipAxisCount;
    }
};

// Self-contained stack-allocated pair binding a PreparedGeologicalColumnStack to its owned SharedColumnHorizonProfile
// for single-column queries and unit tests; copy and move operations safely rebind the internal horizon pointer.
struct OwnedGeologicalColumnStack {
    SharedColumnHorizonProfile horizonProfile{};
    PreparedGeologicalColumnStack columnStack{};

    OwnedGeologicalColumnStack() noexcept {
        columnStack.horizonProfile = &horizonProfile;
    }

    OwnedGeologicalColumnStack(const SharedColumnHorizonProfile& profile,
                               const PreparedGeologicalColumnStack& stack) noexcept
        : horizonProfile(profile), columnStack(stack) {
        columnStack.horizonProfile = &horizonProfile;
    }

    OwnedGeologicalColumnStack(const OwnedGeologicalColumnStack& other) noexcept
        : horizonProfile(other.horizonProfile), columnStack(other.columnStack) {
        columnStack.horizonProfile = &horizonProfile;
    }

    OwnedGeologicalColumnStack& operator=(const OwnedGeologicalColumnStack& other) noexcept {
        if (this != &other) {
            horizonProfile = other.horizonProfile;
            columnStack = other.columnStack;
            columnStack.horizonProfile = &horizonProfile;
        }
        return *this;
    }

    OwnedGeologicalColumnStack(OwnedGeologicalColumnStack&& other) noexcept
        : horizonProfile(other.horizonProfile), columnStack(other.columnStack) {
        columnStack.horizonProfile = &horizonProfile;
    }

    OwnedGeologicalColumnStack& operator=(OwnedGeologicalColumnStack&& other) noexcept {
        if (this != &other) {
            horizonProfile = other.horizonProfile;
            columnStack = other.columnStack;
            columnStack.horizonProfile = &horizonProfile;
        }
        return *this;
    }

    [[nodiscard]] operator const PreparedGeologicalColumnStack&() const noexcept {
        return columnStack;
    }

    [[nodiscard]] operator PreparedGeologicalColumnStack&() noexcept {
        return columnStack;
    }

    [[nodiscard]] bool operator==(const OwnedGeologicalColumnStack& other) const noexcept {
        return horizonProfile == other.horizonProfile && columnStack == other.columnStack;
    }
};

} // namespace derivean::engine::terrainArchetypes
