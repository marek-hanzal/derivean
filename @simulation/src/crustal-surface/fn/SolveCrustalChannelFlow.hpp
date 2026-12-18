#pragma once

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

namespace derivean::simulation::crustalSurface {

struct CrustalChannelFlowSummary {
    double transportedCrustVolumeCubicMeters = 0.0;
    double maximumVolumeConservationRelativeError = 0.0;
    double maximumSpeciesVolumeConservationRelativeError = 0.0;
    bool attemptedActiveStep = false;
    std::uint32_t activeEdgeCount = 0U;
    std::uint32_t activeSetIterationsCompleted = 0U;
    std::uint32_t adaptiveSubstepsCompleted = 1U;
    std::uint32_t kktSignViolationCount = 0U;
    std::uint32_t donorClampSubstepCount = 0U;
    std::uint32_t airyOvershootSubstepCount = 0U;
    std::uint32_t unconvergedSubstepCount = 0U;
};

// Unconditionally monotone, mass- and multi-species-conserving implicit backward-Euler ductile orogenic gravitational
// collapse / lower-crustal channel-flow solver on L_surface (Bird 1991; Clark & Royden 2000; Beaumont et al. 2001;
// Rey, Vanderhaeghe & Teyssier 2001). Evaluates EOS Arrhenius ductile channels and brittle-ductile crustal yield
// strength locally; produces exact 0.0 transport on cold low-relief cratons and below-yield mountains (e.g. cold 4 km
// ridges) while spreading over-thickened warm collisional orogens into realistic 6-10 km plateaus without 2*dt spikes.
[[nodiscard]] CrustalChannelFlowSummary solveImplicitCrustalChannelFlow(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    core::WorkQueue* workQueue = nullptr, std::uint32_t forcedFixedSubstepCount = 0U);

} // namespace derivean::simulation::crustalSurface
