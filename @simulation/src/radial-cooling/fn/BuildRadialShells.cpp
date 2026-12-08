#include "radial-cooling/fn/BuildRadialShells.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::radialCooling {

std::vector<RadialThermalShell> buildRadialShells(
    const thermalSphere::ThermalSphereProperties& sphere,
    double firstShellThicknessMeters,
    double shellGrowth
) {
    std::vector<RadialThermalShell> shells;
    const double volumetricHeatCapacity = sphere.densityKilogramsPerCubicMeter *
        sphere.specificHeatCapacityJoulesPerKilogramKelvin;
    double outerDepthMeters = 0.0;
    double shellThicknessMeters = firstShellThicknessMeters;
    while (outerDepthMeters < sphere.radiusMeters) {
        const double innerDepthMeters = std::min(sphere.radiusMeters, outerDepthMeters + shellThicknessMeters);
        const double outerRadiusRatio = (sphere.radiusMeters - outerDepthMeters) / sphere.radiusMeters;
        const double innerRadiusRatio = (sphere.radiusMeters - innerDepthMeters) / sphere.radiusMeters;
        // Factor the difference of cubed radii to preserve the volume of thin surface shells.
        const double volumePerSquareMeter = (innerDepthMeters - outerDepthMeters) / 3.0 *
            (outerRadiusRatio * outerRadiusRatio + outerRadiusRatio * innerRadiusRatio + innerRadiusRatio * innerRadiusRatio);
        const double midpointDepthMeters = std::midpoint(outerDepthMeters, innerDepthMeters);
        if (!shells.empty()) {
            auto& outerShell = shells.back();
            outerShell.inwardBoundaryDepthMeters = outerDepthMeters;
            outerShell.inwardConductanceWattsPerSquareMeterKelvin =
                sphere.thermalConductivityWattsPerMeterKelvin * outerRadiusRatio * outerRadiusRatio /
                (midpointDepthMeters - outerShell.midpointDepthMeters);
        }
        shells.push_back({midpointDepthMeters, volumetricHeatCapacity * volumePerSquareMeter});
        outerDepthMeters = innerDepthMeters;
        shellThicknessMeters *= shellGrowth;
    }
    return shells;
}

} // namespace derivean::simulation::radialCooling
