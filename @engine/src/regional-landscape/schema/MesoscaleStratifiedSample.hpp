#pragma once

#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

// Blended 16 m stratified mesoscale incision, exposed horizon lithology, perched subsurface fluid table, and
// valley-wall outcrop seepage sample evaluated with breakline-preserving reconstruction across active scarps & benches.
struct MesoscaleStratifiedSample {
    double elevationDeltaMeters = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    std::uint32_t exposedStratigraphicHorizonIndex = 0U;
    float exposedHorizonMaficSilicateFraction = 0.0f;
    float exposedHorizonFelsicSilicateFraction = 0.0f;
    float exposedHorizonCoarseClasticFraction = 0.0f;
    float exposedHorizonFineClasticFraction = 0.0f;
    float exposedHorizonCarbonateFraction = 0.0f;
    float exposedHorizonEvaporiteFraction = 0.0f;
    float exposedHorizonSurfaceIronFraction = 0.0f;
    float exposedHorizonPorosityFraction = 0.0f;
    float exposedHorizonCementationFraction = 1.0f;
    float exposedHorizonBrittleDamageFraction = 0.0f;
    float exposedHorizonCompetenceFraction = 0.5f;
    double subsurfaceFluidTableHeadMeters = 0.0;
    float subsurfaceSaturatedThicknessMeters = 0.0f;
    float seepageFaceDischargeCubicMetersPerSecond = 0.0f;
    float seepageFaceWetnessWeight = 0.0f;
    float breaklineSharpnessWeight = 0.0f;
    bool hasActiveOutcropSeepage = false;
    bool applied = false;
};

} // namespace derivean::engine::regionalLandscape
