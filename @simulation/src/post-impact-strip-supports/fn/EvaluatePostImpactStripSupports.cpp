#include "post-impact-strip-supports/fn/EvaluatePostImpactStripSupports.hpp"

#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

namespace {

constexpr double youngModulus = silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin;

[[nodiscard]] parallelBrittleBonds::ParallelBondLoading stripLoading(LidBondGeometry geometry) noexcept {
    const double area = geometry.centerSpacingMeters * geometry.faceHeightMeters;
    const double oneCellStiffness = youngModulus * area / geometry.centerSpacingMeters;
    const double separationWork = 2.0 * olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter * area;
    // The local driving section spans three faces (the two supported rows and their bordering row).
    // The two supports each span one face and have gauge lengths of one and two cells.
    return {
        3.0 * oneCellStiffness, {oneCellStiffness, 0.5 * oneCellStiffness}, {separationWork, separationWork}};
}

[[nodiscard]] double stripDisplacement(LidBondGeometry geometry, double tractionPascals) noexcept {
    return std::max(0.0, tractionPascals) * geometry.centerSpacingMeters / youngModulus;
}

} // namespace

parallelBrittleBonds::ParallelBondReading sampleIntactPostImpactStripSupports(
    LidBondGeometry geometry, double tractionPascals, double ageSeconds) noexcept {
    return parallelBrittleBonds::sampleIntactParallelBondLoading(
        stripLoading(geometry), stripDisplacement(geometry, tractionPascals), ageSeconds);
}

parallelBrittleBonds::ParallelBondReading evaluatePostImpactStripSupports(
    const std::optional<parallelBrittleBonds::ParallelBondReading>& previous, LidBondGeometry geometry,
    double tractionPascals, double ageSeconds, double fractionOfStep) noexcept {
    const double endDisplacement = stripDisplacement(geometry, tractionPascals);
    const double imposedDisplacement = previous
        ? std::lerp(previous->imposedDisplacementMeters, endDisplacement, fractionOfStep) : endDisplacement;
    return parallelBrittleBonds::evaluateParallelBondLoading(previous, stripLoading(geometry), imposedDisplacement, ageSeconds);
}

} // namespace derivean::simulation::postImpact
