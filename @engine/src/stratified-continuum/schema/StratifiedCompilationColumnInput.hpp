#pragma once

#include <array>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

// Pure physics-named column boundary input extracted from planetary and mesoscale relief for compiling a
// StratifiedMatterVolumeTile without coupling continuum solver code to named geological entities.
struct StratifiedCompilationColumnInput {
    double surfaceElevationMeters = 0.0;
    double macroSlopeMagnitude = 0.0;
    double temperatureKelvin = 293.15;
    // Conserved constituent fractions: 0=mafic, 1=felsic, 2=coarseClastic, 3=fineClastic, 4=carbonate, 5=evaporite,
    // 6=surfaceIron.
    std::array<double, 7U> constituentMassFractions{};
    double porosityFraction = 0.18;
    double cementationFraction = 0.65;
    double brittleDamageFraction = 0.0;
    double competenceFraction = 0.5;
    double regolithCoverThicknessMeters = 0.0;
    double subsurfaceFluidTableHeadMeters = -1.0e6;
    double subsurfaceSaturatedThicknessMeters = 0.0;
    double seepageDischargeCubicMetersPerSecond = 0.0;
    double seepageWetnessFraction = 0.0;
    double signedHorizontalConvergencePerSecond = 0.0;
    glm::dvec3 beddingNormalUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeUnit{1.0, 0.0, 0.0};
    bool hasActiveOutcropSeepage = false;
    bool submergedUnderStandingLiquid = false;
    bool moltenSurfaceActive = false;
    bool mesoscaleApplied = false;
};

} // namespace derivean::engine::stratifiedContinuum
