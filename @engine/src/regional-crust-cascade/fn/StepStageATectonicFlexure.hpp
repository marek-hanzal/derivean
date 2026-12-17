#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct StageAKinematicFields {
    std::vector<float> spacingU;
    std::vector<float> spacingV;
    std::vector<float> cellArea;
    std::vector<glm::vec3> tangentUnitU;
    std::vector<glm::vec3> tangentUnitV;
    std::vector<float> horizonElevationMeters;
    std::vector<float> velocityU;
    std::vector<float> velocityV;
    std::vector<float> initialDamage;
    std::vector<float> flexuralWavenumberSquared;
    std::vector<float> flexuralYieldScale;
    std::vector<float> tectonicActivity;
    std::vector<float> shearMagnitude;
    std::vector<float> principalAnisotropy;
    std::vector<float> fluidDensityKilogramsPerCubicMeter;
    std::vector<float> fluidViscosityPascalSeconds;
    std::vector<float> rockCohesionPascals;
};

// Computes continuous 2D plate strain-rate tensor E = 0.5*(grad(v) + grad(v)^T) combined smoothly with Artyushkov
// (1973) topographic deviatoric stress-alignment on pre-crater L_surface elevation with zero cube-face (U, V) bias.
void computeStageATectonicStressField(std::span<const float> baseElevationMeters, StageAKinematicFields& fields,
                                      std::vector<float>& principalAxisUOut, std::vector<float>& principalAxisVOut,
                                      std::vector<float>& principalAnisotropyOut, std::vector<float>& convergenceOut,
                                      core::WorkQueue* workQueue = nullptr);

// Two-pass conservative finite-volume thin-plate biharmonic flexure (M = -D * laplacian(w), delta_w = div(alpha *
// grad(M) + J_tectonic)) paired with Anderson (1951) damage localization (Turcotte & Schubert 2014). Strictly conserves
// discrete area-weighted volume (sum A_i * delta_w_i == 0) and is rotationally invariant across cube-face seams.
void stepStageAFlexuralAndDamageLocalization(
    const StageAKinematicFields& fields, std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> convergence, std::span<const float> elevationMeters, std::span<const float> damage,
    std::vector<float>& deflectionInOut, std::vector<float>& bendingMomentInOut, std::vector<float>& nextDamageOut,
    std::vector<float>& nextDeflectionScratch, std::vector<float>& nextMomentScratch,
    std::vector<float>& deltaDeflectionOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
