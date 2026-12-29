#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

inline constexpr std::size_t maximumCompilationStratigraphicHorizons = 16U;

// Single conservatively disaggregated stratigraphic horizon layer extracted from authoritative ColumnStratigraphy +
// StratigraphicSubgrid + 3D brittle-discontinuity deformation for compiling a StratifiedMatterVolumeTile column.
struct StratifiedCompilationHorizonLayer {
    // Conserved solid mineral areal masses [kg/m^2] ordered identically to catalog solid end-members [0..6]:
    // 0=maficSilicate, 1=felsicSilicate, 2=coarseSiliciclastic, 3=fineArgillaceous,
    // 4=carbonateCrystalline (full CaCO3 equivalent mineral mass), 5=evaporiteCrystalline, 6=ironOxide.
    std::array<double, solidConstituentEndMemberCount> constituentSolidMassKilogramsPerSquareMeter{};
    double poreFluidMassKilogramsPerSquareMeter = 0.0;
    // Conserved dissolved reactive solute areal masses [kg/m^2] matching ReactiveSoluteSpeciesRow [0..3].
    std::array<double, maximumReactiveSoluteSpeciesCount> dissolvedSoluteMassKilogramsPerSquareMeter{};
    double bottomElevationMeters = 0.0;
    double topElevationMeters = 0.0;
    double porosityFraction = 0.15;
    double cementationFraction = 0.65;
    double brittleDamageFraction = 0.0;
    double fabricCoherenceFraction = 0.0;
    double temperatureKelvin = 293.15;
};

// Pure physics-named column boundary input extracted from authoritative planetary stratigraphy, 3D structural fields,
// and mesoscale relief for compiling a StratifiedMatterVolumeTile without coupling continuum solvers to named
// geological entities.
struct StratifiedCompilationColumnInput {
    double surfaceElevationMeters = 0.0;
    double macroSlopeMagnitude = 0.0;
    double temperatureKelvin = 293.15;
    // Conserved constituent fractions: 0=mafic, 1=felsic, 2=coarseSiliciclastic, 3=fineArgillaceous,
    // 4=carbonate, 5=evaporite, 6=ironOxide.
    std::array<double, solidConstituentEndMemberCount> constituentMassFractions{};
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
    double structuralVerticalOffsetMeters = 0.0;
    double structuralCrushedZoneDamageAddition = 0.0;
    double structuralContactCementationBoost = 0.0;
    glm::dvec3 beddingNormalUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeUnit{1.0, 0.0, 0.0};
    std::uint32_t horizonCount = 0U;
    std::array<StratifiedCompilationHorizonLayer, maximumCompilationStratigraphicHorizons> horizons{};
    bool hasAuthoritativeHorizonStack = false;
    bool hasActiveOutcropSeepage = false;
    bool submergedUnderStandingLiquid = false;
    bool moltenSurfaceActive = false;
    bool mesoscaleApplied = false;
};

} // namespace derivean::engine::stratifiedContinuum
