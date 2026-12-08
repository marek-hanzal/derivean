#include "phase-mobility/fn/ComputeMobileSettlingFlow.hpp"

#include "radial-segregation/fn/ComputeRadialSettlingFace.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::phaseMobility {

radialSegregation::RadialSettlingFace computeMobileSettlingFlow(
    const dropletSettling::LiquidSettlingProperties& material, double faceRadiusMeters, double enclosedMassKilograms,
    MobileVolumes outer, MobileVolumes inner
) noexcept {
    const double outerLiquid = outer.dispersedFractionOfCell + outer.carrierFractionOfCell;
    const double innerLiquid = inner.dispersedFractionOfCell + inner.carrierFractionOfCell;
    // The shared aperture approximates liquid area by the smaller adjacent liquid volume fraction.
    const double openFraction = std::min(outerLiquid, innerLiquid);
    if (openFraction <= 0.0) {
        return {};
    }
    const auto fullArea = radialSegregation::computeRadialSettlingFace(material, faceRadiusMeters, enclosedMassKilograms,
        outer.dispersedFractionOfCell / outerLiquid, inner.dispersedFractionOfCell / innerLiquid);
    return {openFraction * fullArea.inwardRateCubicMetersPerSecond, openFraction * fullArea.maximumRateCubicMetersPerSecond};
}

double limitMobileTransferCubicMeters(
    double requestedInwardVolumeCubicMeters, MobileVolumes outer, MobileVolumes inner,
    double outerVolumeCubicMeters, double innerVolumeCubicMeters
) noexcept {
    const double availableVolume = requestedInwardVolumeCubicMeters >= 0.0 ?
        std::min(outer.dispersedFractionOfCell * outerVolumeCubicMeters, inner.carrierFractionOfCell * innerVolumeCubicMeters) :
        std::min(inner.dispersedFractionOfCell * innerVolumeCubicMeters, outer.carrierFractionOfCell * outerVolumeCubicMeters);
    return std::copysign(std::min(std::abs(requestedInwardVolumeCubicMeters), availableVolume), requestedInwardVolumeCubicMeters);
}

} // namespace derivean::simulation::phaseMobility
