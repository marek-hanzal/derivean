#include "post-impact-cooling/fn/BuildPostImpactCoolingShells.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] double conductivityAtDepth(double depthMeters) noexcept {
    return depthMeters < surfaceRadiusMeters - coreRadiusMeters ?
        mantleConductivityWattsPerMeterKelvin : coreConductivityWattsPerMeterKelvin;
}

[[nodiscard]] double normalizedRadius(double depthMeters) noexcept {
    return (surfaceRadiusMeters - depthMeters) / surfaceRadiusMeters;
}

[[nodiscard]] double radialResistance(double outerDepthMeters, double innerDepthMeters, double conductivity) noexcept {
    return (innerDepthMeters - outerDepthMeters) /
        (conductivity * normalizedRadius(outerDepthMeters) * normalizedRadius(innerDepthMeters));
}

} // namespace

std::vector<mixtureRadialCooling::MixtureCoolingShell> buildPostImpactCoolingShells(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, double firstThicknessMeters, double growth
) {
    constexpr double mantleDepthMeters = surfaceRadiusMeters - coreRadiusMeters;
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    double outerDepthMeters = 0.0;
    for (double thicknessMeters = firstThicknessMeters; outerDepthMeters < surfaceRadiusMeters; thicknessMeters *= growth) {
        const double layerBottomMeters = outerDepthMeters < mantleDepthMeters ? mantleDepthMeters : surfaceRadiusMeters;
        const double innerDepthMeters = std::min(layerBottomMeters, outerDepthMeters + thicknessMeters);
        if (!(innerDepthMeters > outerDepthMeters)) {
            return {};
        }
        const double midpointDepthMeters = std::midpoint(outerDepthMeters, innerDepthMeters);
        const auto initial = samplePostImpactState(midpointDepthMeters);
        if (!initial) {
            return {};
        }

        const double outerRadiusRatio = normalizedRadius(outerDepthMeters);
        const double innerRadiusRatio = normalizedRadius(innerDepthMeters);
        const double volumePerSquareMeter = (innerDepthMeters - outerDepthMeters) / 3.0 *
            (outerRadiusRatio * outerRadiusRatio + outerRadiusRatio * innerRadiusRatio + innerRadiusRatio * innerRadiusRatio);
        const double massPerSquareMeter = volumePerSquareMeter * initial->densityKilogramsPerCubicMeter;
        const double coreMassPerSquareMeter = massPerSquareMeter * initial->metallicIronMassFraction;
        const std::array constituents{
            mixtureCooling::MixtureConstituent{massPerSquareMeter - coreMassPerSquareMeter, coolingMaterials[0]},
            mixtureCooling::MixtureConstituent{coreMassPerSquareMeter, coolingMaterials[1]},
        };
        const double enthalpy = mixtureCooling::computeMixtureEnthalpyJoules(constituents,
            {initial->temperatureKelvin, initial->liquidVolumeFraction}, enthalpyTable.referenceTemperatureKelvin);
        const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(
            enthalpyTable, mixtureCooling::mixtureConstituentMasses(constituents), enthalpy);
        if (!equilibrium) {
            return {};
        }
        if (!shells.empty()) {
            auto& outer = shells.back();
            // The common face sees the two spherical half-shell resistances in series.
            const double outerResistance = radialResistance(outer.midpointDepthMeters, outerDepthMeters,
                conductivityAtDepth(outer.midpointDepthMeters));
            const double innerResistance = radialResistance(outerDepthMeters, midpointDepthMeters,
                conductivityAtDepth(midpointDepthMeters));
            outer.inwardConductanceWattsPerSquareMeterKelvin = 1.0 / (outerResistance + innerResistance);
        }
        shells.push_back({midpointDepthMeters, enthalpy, constituents, 0.0, 0.0, *equilibrium,
            innerDepthMeters, volumePerSquareMeter});
        outerDepthMeters = innerDepthMeters;
    }
    return shells;
}

} // namespace derivean::simulation::postImpact
