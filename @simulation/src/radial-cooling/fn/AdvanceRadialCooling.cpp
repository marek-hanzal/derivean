#include "radial-cooling/fn/AdvanceRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"

#include <numeric>

namespace derivean::simulation::radialCooling {

namespace {

double solveSurfaceTemperature(double availableTemperatureKelvin, double resistance, double emissivity) noexcept {
    double lowerTemperatureKelvin = 0.0;
    double upperTemperatureKelvin = availableTemperatureKelvin;
    // The boundary equation is strictly increasing on this interval. Bisection reaches the FP64 bracket.
    while (true) {
        const double temperatureKelvin = std::midpoint(lowerTemperatureKelvin, upperTemperatureKelvin);
        if (temperatureKelvin == lowerTemperatureKelvin || temperatureKelvin == upperTemperatureKelvin) {
            return temperatureKelvin;
        }
        const double flux = material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, temperatureKelvin, 0.0);
        if (temperatureKelvin + resistance * flux > availableTemperatureKelvin) {
            upperTemperatureKelvin = temperatureKelvin;
        } else {
            lowerTemperatureKelvin = temperatureKelvin;
        }
    }
}

} // namespace

double advanceRadialCooling(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double stepSeconds
) noexcept {
    // Implicit Fourier transfer (docs/credits.md). Eliminate the linear interior equations from
    // the centre outward and keep each temperature drop as a function of its outer neighbour.
    double inwardDropKelvin = 0.0;
    double inwardWeight = 0.0;
    double surfaceResponse = 0.0;
    for (std::size_t shellIndex = shells.size(); shellIndex > 0U; --shellIndex) {
        auto& shell = shells[shellIndex - 1U];
        const double inverseStepCapacity = stepSeconds / shell.heatCapacityJoulesPerSquareMeterKelvin;
        const double inwardTransfer = shell.inwardConductanceWattsPerSquareMeterKelvin * inverseStepCapacity;
        const double outwardTransfer = shellIndex > 1U
            ? shells[shellIndex - 2U].inwardConductanceWattsPerSquareMeterKelvin * inverseStepCapacity : 0.0;
        const double diagonal = 1.0 + outwardTransfer + inwardTransfer * (1.0 - inwardWeight);
        shell.unforcedDropKelvin = (shell.temperatureDropKelvin + inwardTransfer * inwardDropKelvin) / diagonal;
        shell.outwardWeight = outwardTransfer / diagonal;
        inwardWeight = shell.outwardWeight;
        inwardDropKelvin = shell.unforcedDropKelvin;
        surfaceResponse = inverseStepCapacity / diagonal;
    }

    auto& surfaceShell = shells.front();
    const double midpointRadiusRatio = 1.0 - surfaceShell.midpointDepthMeters / sphere.radiusMeters;
    const double surfaceResistance = surfaceShell.midpointDepthMeters /
        (sphere.thermalConductivityWattsPerMeterKelvin * midpointRadiusRatio);
    const double surfaceTemperatureKelvin = solveSurfaceTemperature(
        sphere.initialTemperatureKelvin - surfaceShell.unforcedDropKelvin,
        surfaceResponse + surfaceResistance, sphere.emissivity
    );
    const double surfaceRadiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        sphere.emissivity, surfaceTemperatureKelvin, 0.0
    );
    surfaceShell.temperatureDropKelvin = surfaceShell.unforcedDropKelvin + surfaceResponse * surfaceRadiation;
    double outwardDropKelvin = surfaceShell.temperatureDropKelvin;
    for (auto& shell : shells.subspan(1)) {
        shell.temperatureDropKelvin = shell.unforcedDropKelvin + shell.outwardWeight * outwardDropKelvin;
        outwardDropKelvin = shell.temperatureDropKelvin;
    }
    return surfaceTemperatureKelvin;
}

} // namespace derivean::simulation::radialCooling
