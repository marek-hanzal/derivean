#pragma once

#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Per-cell smooth L_surface stratigraphic profile sampled once across a 304 x 304 Stage B tile so differential rock
// strength at real geological contacts evolves dynamically as elevation shifts during the 16 m continuum solve.
struct StageBStratigraphicProfileGrid {
    std::vector<float> horizonElevationMeters;
    std::vector<std::array<float, 3U>> upperLayerThicknessesMeters;
    std::vector<std::array<float, surfaceExplorer::surfaceStratigraphyLayerCount>> layerCompetence;
};

// Synchronous single-stencil-radius step of Pollard & Aydin (1988) / Anderson (1951) conjugate brittle fracture &
// jointing localization on 16 m bedrock, updating effective stratigraphic competence and rockDamage without modifying
// elevation (strict mass conservation is enforced by the paired Roering finite-volume step).
void stepStageBConjugateJointingAndStratigraphy(
    std::span<const float> spacingU, std::span<const float> spacingV, std::span<const float> cellArea,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::span<const float> elevationMeters,
    std::span<const float> granularThicknessMeters, std::span<const float> initialDamage,
    const StageBStratigraphicProfileGrid& stratigraphy, std::span<const float> jointDamageIn,
    std::vector<float>& nextJointDamageOut, std::vector<float>& effectiveRockDamageOut,
    std::vector<float>& effectiveCompetenceOut, core::WorkQueue* workQueue = nullptr,
    std::span<const float> rockCohesionPascals = {});

} // namespace derivean::engine::regionalCrustCascade
