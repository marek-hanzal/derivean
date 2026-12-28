#pragma once

#include "brittle-discontinuity/schema/StructuralFieldEvaluation.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "mesoscale-incision/schema/SubsurfaceFluidTable.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

// Authoritative ~16 m mesoscale tile state combining 3D deformed stratigraphy, upstream coarse-grid fluid inflows,
// differential bedrock incision, conservative hillslope/talus transport, and quasi-steady subsurface seepage.
struct DifferentialIncisionTile {
    std::uint32_t gridSide = 0U;
    std::uint32_t coreSideCells = 0U;
    std::uint32_t apronCells = 0U;
    double nodeSpacingMeters = mesoscaleReferenceNodeSpacingMeters;

    glm::dvec3 centerOriginDirection{0.0, 1.0, 0.0};
    glm::dvec3 eastUnitDirection{1.0, 0.0, 0.0};
    glm::dvec3 northUnitDirection{0.0, 0.0, 1.0};
    glm::dvec3 radialUpUnitDirection{0.0, 1.0, 0.0};
    double referenceDatumElevationMeters = 0.0;
    brittleDiscontinuity::TectonicStrainRegimeInput baseRegimeInput{};

    std::vector<StratifiedHorizonProfile> horizonProfiles;
    std::vector<std::uint32_t> nodeProfileIndices;
    // Optional per-node continuous top elevation shift [m] (when populated, profiles use baseElevationMeters =
    // -totalThickness and each 16 m node anchors its horizon stack continuously at nodeProfileTopElevationMeters).
    std::vector<double> nodeProfileTopElevationMeters;
    // Optional per-node continuous Lagrangian tectonic regime (when populated, preserves Lagrangian
    // crustMaterialOriginDirection and planet-global regime inputs across Voronoi and tile boundaries).
    std::vector<brittleDiscontinuity::TectonicStrainRegimeInput> nodeRegimeInputs;

    std::vector<double> surfaceElevationMeters;
    std::vector<double> initialElevationMeters;
    std::vector<double> tectonicUpliftRateMetersPerYear;
    std::vector<double> baseLevelElevationMeters;
    std::vector<double> precipitationRateMetersPerSecond;
    std::vector<double> boundaryInflowDischargeCubicMetersPerSecond;
    std::vector<double> glacierPresenceFraction;
    std::vector<double> vegetationCoverFraction;
    std::vector<std::uint8_t> submergedMask;
    std::vector<std::uint8_t> boundaryOutletMask;

    std::vector<double> alluviumDepthMeters;
    std::vector<double> talusDepthMeters;
    std::vector<double> accumulatedDischargeCubicMetersPerSecond;
    std::vector<std::uint32_t> exposedHorizonIndices;
    std::vector<double> evaluatedErodibilityPerYear;
    std::vector<double> evaluatedCriticalSlopeGradient;
    std::vector<brittleDiscontinuity::StructuralFieldEvaluation> structuralEvaluations;

    PorousPermeabilityField permeabilityField{};
    SubsurfaceFluidTable subsurfaceFluidTable{};

    double initialSolidVolumeCubicMeters = 0.0;
    double finalSolidVolumeCubicMeters = 0.0;
    double cumulativeUpliftVolumeCubicMeters = 0.0;
    double cumulativeBoundarySedimentExportCubicMeters = 0.0;
    double cumulativeBoundaryHillslopeExportCubicMeters = 0.0;
    double relativeSolidVolumeBalanceError = 0.0;
};

} // namespace derivean::engine::mesoscaleIncision
