#include "mixture-radial-convection/fn/PrepareMixtureRadialConvection.hpp"

#include "cooling-settling-sphere/fn/AdvanceSphereSettling.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "phase-mobility/fn/ComputeMobileVolumes.hpp"
#include "thermal-convection/fn/ComputeConvectiveDiffusivity.hpp"
#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mixtureRadialConvection {

bool prepareMixtureRadialConvection(std::span<mixtureRadialCooling::MixtureCoolingShell> shells,
    std::span<const coolingSettlingSphere::CoupledSphereFace> faces,
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const thermalConvection::ThermalConvectionProperties& convection, double surfaceTemperatureKelvin) noexcept {
    using mixtureRadialCooling::MixtureCoolingShell;
    const auto& material = configuration.sphere.material;
    const double radius = configuration.sphere.radiusMeters;
    if (shells.empty() || faces.size() != shells.size() + 1U) {
        return false;
    }
    const auto mobileVolumes = [&](const MixtureCoolingShell& shell, mixtureCooling::MixtureEquilibrium equilibrium) {
        return phaseMobility::computeMobileVolumes(coolingSettlingSphere::dispersedVolumeFraction(shell, material),
            equilibrium, configuration.dispersedEnthalpy, configuration.carrierEnthalpy);
    };
    const auto solidFraction = [](phaseMobility::MobileVolumes mobile) {
        return std::clamp(1.0 - (mobile.dispersedFractionOfCell + mobile.carrierFractionOfCell), 0.0, 1.0);
    };
    auto surfaceEquilibrium = shells.front().equilibrium;
    surfaceEquilibrium.temperatureKelvin = surfaceTemperatureKelvin;
    const double lidDepth = thermalProfile::findSurfaceConnectedThresholdDepthMeters(
        std::span<const MixtureCoolingShell>{shells}, solidFraction(mobileVolumes(shells.front(), surfaceEquilibrium)),
        convection.maximumMobileSolidFraction, radius, &MixtureCoolingShell::midpointDepthMeters,
        [&](const MixtureCoolingShell& shell) { return solidFraction(mobileVolumes(shell, shell.equilibrium)); });
    const double carrierHeatCapacity = material.carrierDensityKilogramsPerCubicMeter *
        configuration.carrierEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin;
    auto outerMobile = mobileVolumes(shells.front(), shells.front().equilibrium);
    for (std::size_t faceIndex = 1U; faceIndex < shells.size(); ++faceIndex) {
        auto& outer = shells[faceIndex - 1U];
        const auto& inner = shells[faceIndex];
        const auto& face = faces[faceIndex];
        const auto innerMobile = mobileVolumes(inner, inner.equilibrium);
        const double openCarrier = std::min(outerMobile.carrierFractionOfCell, innerMobile.carrierFractionOfCell);
        const double solidAtFace = std::max(solidFraction(outerMobile), solidFraction(innerMobile));
        outerMobile = innerMobile;
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = 0.0;
        const double depth = outer.inwardBoundaryDepthMeters;
        const double temperatureDifference = inner.equilibrium.temperatureKelvin - outer.equilibrium.temperatureKelvin;
        if (depth <= lidDepth || temperatureDifference <= 0.0 || face.radiusMeters <= 0.0 || openCarrier <= 0.0) {
            continue;
        }
        const double spacing = inner.midpointDepthMeters - outer.midpointDepthMeters;
        const double gravityAtFace = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
            (face.transfer.enclosedMassKilograms / face.radiusMeters) / face.radiusMeters;
        const double eddyDiffusivity = thermalConvection::computeConvectiveDiffusivitySquareMetersPerSecond(
            temperatureDifference / spacing, std::min(depth - lidDepth, face.radiusMeters),
            gravityAtFace, material.carrierDensityKilogramsPerCubicMeter, solidAtFace, convection);
        const double radiusRatio = face.radiusMeters / radius;
        const double conductance = (eddyDiffusivity / spacing) * carrierHeatCapacity * openCarrier * radiusRatio * radiusRatio;
        if (!std::isfinite(conductance) || conductance < 0.0) {
            return false;
        }
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = conductance;
    }
    return true;
}

} // namespace derivean::simulation::mixtureRadialConvection
