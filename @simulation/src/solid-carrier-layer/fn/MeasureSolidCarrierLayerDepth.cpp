#include "solid-carrier-layer/fn/MeasureSolidCarrierLayerDepth.hpp"

#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::solidCarrierLayer {

double measureSolidCarrierLayerDepthMeters(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    const materialEnthalpy::MaterialEnthalpyProperties& carrier, double surfaceTemperatureKelvin, double radiusMeters
) noexcept {
    using mixtureRadialCooling::MixtureCoolingShell;
    const double solidusKelvin = carrier.fusion.solidusKelvin;
    if (shells.empty() || !std::isfinite(surfaceTemperatureKelvin) || !(surfaceTemperatureKelvin <= solidusKelvin)) {
        return 0.0;
    }

    // Composition and an isothermal phase change are known per shell, with no resolved interface inside it.
    const bool hasIsothermalTransition = carrier.fusion.liquidusKelvin == solidusKelvin;
    const auto firstDisconnected = std::ranges::find_if(shells, [&](const MixtureCoolingShell& shell) {
        const double temperatureKelvin = shell.equilibrium.temperatureKelvin;
        return !(shell.constituentsPerSquareMeter[1].massKilograms > 0.0) ||
            (hasIsothermalTransition && (!(temperatureKelvin <= solidusKelvin) ||
                (temperatureKelvin == solidusKelvin && shell.equilibrium.isothermalMeltFraction > 0.0)));
    });
    const auto connectedShells = shells.first(static_cast<std::size_t>(firstDisconnected - shells.begin()));
    if (connectedShells.empty()) {
        return 0.0;
    }
    const double connectedLimitMeters =
        firstDisconnected == shells.end() ? radiusMeters : connectedShells.back().inwardBoundaryDepthMeters;
    return thermalProfile::findSurfaceConnectedThresholdDepthMeters(
        connectedShells, -surfaceTemperatureKelvin, -solidusKelvin, connectedLimitMeters,
        &MixtureCoolingShell::midpointDepthMeters, [](const MixtureCoolingShell& shell) {
            return -shell.equilibrium.temperatureKelvin;
        });
}

} // namespace derivean::simulation::solidCarrierLayer
