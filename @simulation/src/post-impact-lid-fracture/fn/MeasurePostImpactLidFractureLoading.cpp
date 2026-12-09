#include "post-impact-lid-fracture/fn/MeasurePostImpactLidFractureLoading.hpp"

#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

namespace derivean::simulation::postImpact {

std::optional<PostImpactLidFractureLoading> measurePostImpactLidFractureLoading(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, LidBondGeometry geometry) {
    const double height = geometry.faceHeightMeters;
    if (solidDepthMeters < 2.0 * height) return std::nullopt;
    const double length = geometry.centerSpacingMeters;
    const double faceArea = length * height;
    const double axial = silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin * faceArea / length;
    // Both banks shear over a half-cell footprint and each slips by half the opening difference.
    const double shear = silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin * length * length / (4.0 * height);
    const double work = 2.0 * olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter * faceArea;
    const double surfaceForce = faceArea * measurePostImpactLidLayerStressPascals(shells, surfaceTemperatureKelvin,
        solidDepthMeters, 0.0, height);
    const double deeperForce = faceArea * measurePostImpactLidLayerStressPascals(shells, surfaceTemperatureKelvin,
        solidDepthMeters, height, 2.0 * height);
    return PostImpactLidFractureLoading{{axial, shear, work}, {surfaceForce, deeperForce}};
}

} // namespace derivean::simulation::postImpact
