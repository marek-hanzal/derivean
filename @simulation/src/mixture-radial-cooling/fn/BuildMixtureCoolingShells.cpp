#include "mixture-radial-cooling/fn/BuildMixtureCoolingShells.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::mixtureRadialCooling {

namespace {

[[nodiscard]] double radialVolumeFactor(double outerRadius, double innerRadius) noexcept {
    return outerRadius * outerRadius + outerRadius * innerRadius + innerRadius * innerRadius;
}

} // namespace

std::vector<MixtureCoolingShell> buildMixtureCoolingShells(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    std::span<const settlingEnthalpy::CoupledShellReading> source,
    double conductivityWattsPerMeterKelvin, double firstThicknessMeters, double growth
) {
    const double radius = configuration.sphere.radiusMeters;
    const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
    std::vector<MixtureCoolingShell> shells;
    double outerDepth = 0.0;
    double thickness = firstThicknessMeters;
    for (auto parent = source.rbegin(); parent != source.rend(); ++parent) {
        const double parentInnerDepth = radius - parent->innerRadiusMeters;
        const double parentThickness = parent->outerRadiusMeters - parent->innerRadiusMeters;
        const double parentVolumeFactor = radialVolumeFactor(parent->outerRadiusMeters, parent->innerRadiusMeters);
        while (outerDepth < parentInnerDepth) {
            const double innerDepth = std::min(parentInnerDepth, outerDepth + thickness);
            if (!(innerDepth > outerDepth)) {
                return {};
            }
            const double midpointDepth = std::midpoint(outerDepth, innerDepth);
            // A cell belongs to one source shell. Copy source mass and enthalpy in proportion to spherical volume.
            const double sharePerSquareMeter = (innerDepth - outerDepth) / parentThickness *
                radialVolumeFactor(radius - outerDepth, radius - innerDepth) / parentVolumeFactor / surfaceArea;
            const std::array constituents{
                mixtureCooling::MixtureConstituent{parent->dispersedMassKilograms * sharePerSquareMeter, configuration.dispersedEnthalpy},
                mixtureCooling::MixtureConstituent{parent->carrierMassKilograms * sharePerSquareMeter, configuration.carrierEnthalpy},
            };
            const double enthalpy = parent->thermalEnthalpyJoules * sharePerSquareMeter +
                mixtureCooling::computeMixtureEnthalpyJoules(constituents, {configuration.referenceTemperatureKelvin, 0.0}, 0.0);
            const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(
                enthalpyTable, mixtureCooling::mixtureConstituentMasses(constituents), enthalpy);
            if (!equilibrium) {
                return {};
            }
            if (!shells.empty()) {
                auto& outer = shells.back();
                const double radiusRatio = 1.0 - outerDepth / radius;
                outer.inwardConductanceWattsPerSquareMeterKelvin = conductivityWattsPerMeterKelvin * radiusRatio * radiusRatio /
                    (midpointDepth - outer.midpointDepthMeters);
            }
            const double volumePerSquareMeter = (innerDepth - outerDepth) *
                radialVolumeFactor(radius - outerDepth, radius - innerDepth) / (3.0 * radius * radius);
            shells.push_back({midpointDepth, enthalpy, constituents, 0.0, 0.0, *equilibrium, innerDepth, volumePerSquareMeter});
            outerDepth = innerDepth;
            thickness *= growth;
        }
    }
    return shells;
}

} // namespace derivean::simulation::mixtureRadialCooling
