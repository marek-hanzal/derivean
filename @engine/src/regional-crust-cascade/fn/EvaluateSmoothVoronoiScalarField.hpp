#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Symmetric 2x2 tangent Hessian in a Voronoi cell's local geographic (east, north) basis.
struct VoronoiTangentHessian2D {
    double eastEast = 0.0;
    double northNorth = 0.0;
    double eastNorth = 0.0;
};

// Compact C^2 quadratic Hermite Modified Shepard sample (Renka QSHEP2D) for one L_surface Voronoi cell.
// Reproduces constants, linear slopes, and quadratic ridges/peaks/valleys identically (zero periodic waves).
struct VoronoiBrittleFieldSample {
    std::uint32_t cellIndex = 0U;
    core::Vector3Double unitDirection{1.0, 0.0, 0.0};
    core::Vector3Double eastUnit{0.0, 1.0, 0.0};
    core::Vector3Double northUnit{0.0, 0.0, 1.0};
    double elevationMeters = 0.0;
    core::Vector3Double elevationGradient{0.0, 0.0, 0.0};
    VoronoiTangentHessian2D elevationHessian{};
    double crustalThicknessMeters = 12'000.0;
    core::Vector3Double crustalThicknessGradient{0.0, 0.0, 0.0};
    VoronoiTangentHessian2D crustalThicknessHessian{};
    double compressionActivity = 0.0;
    core::Vector3Double compressionActivityGradient{0.0, 0.0, 0.0};
    VoronoiTangentHessian2D compressionActivityHessian{};
    double riftActivity = 0.0;
    core::Vector3Double riftActivityGradient{0.0, 0.0, 0.0};
    VoronoiTangentHessian2D riftActivityHessian{};
    double compressionThrowActivity = 0.0;
    double riftThrowActivity = 0.0;
    double plasticDamage = 0.0;
    double escarpmentActivity = 0.0;
    double throwCapacityMeters = 0.0;
    double flexuralSpacingMeters = 4'800.0;
    double caprockCompetence = 0.75;
};

struct SmoothScalarJet2D {
    double value = 0.0;
    double gradientAxisA = 0.0;
    double gradientAxisB = 0.0;
    double hessianAxisAA = 0.0;
    double hessianAxisBB = 0.0;
    double hessianAxisAB = 0.0;
};

struct SmoothVoronoiBrittleFieldEvaluation {
    SmoothScalarJet2D elevation{};
    SmoothScalarJet2D crustalThickness{};
    SmoothScalarJet2D compressionActivity{};
    SmoothScalarJet2D riftActivity{};
    double crustalThicknessGradientAxisA = 0.0;
    double crustalThicknessGradientAxisB = 0.0;
    double compressionThrowActivity = 0.0;
    double riftThrowActivity = 0.0;
    double plasticDamage = 0.0;
    double escarpmentActivity = 0.0;
    double throwCapacityMeters = 0.0;
    double flexuralSpacingMeters = 4'800.0;
    double caprockCompetence = 0.75;
    double totalPartitionWeight = 0.0;
    bool valid = false;
};

struct VoronoiBrittleSampleBuildResult {
    std::vector<VoronoiBrittleFieldSample> samples;
    bool anyActiveBrittleCell = false;
};

[[nodiscard]] VoronoiBrittleSampleBuildResult buildVoronoiBrittleFieldSamples(
    const RegionalCrustSourceView& sourceView, const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup,
    std::span<const std::uint32_t> touchedVoronoiCells);

[[nodiscard]] SmoothVoronoiBrittleFieldEvaluation evaluateSmoothVoronoiBrittleFields(
    std::span<const VoronoiBrittleFieldSample> samples, const core::Vector3Double& pointDirection,
    const core::Vector3Double& tangentBasisA, const core::Vector3Double& tangentBasisB, double planetRadiusMeters,
    double inverseBlendRadiusSquared, double minimumDotProduct) noexcept;

} // namespace derivean::engine::regionalCrustCascade
