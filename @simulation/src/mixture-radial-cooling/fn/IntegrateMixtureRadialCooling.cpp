#include "mixture-radial-cooling/fn/IntegrateMixtureRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"

#include <algorithm>
#include <vector>

namespace derivean::simulation::mixtureRadialCooling {

std::optional<MixtureCoolingBoundary> integrateMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<MixtureCoolingShell> shells,
    double initialSurfaceTemperatureKelvin, double surfaceResistance, double emissivity,
    double firstStepSeconds, double stepGrowth, double elapsedSeconds,
    PrepareCoolingStep prepareStep, const ObserveCoolingStep& observeStep
) {
    MixtureCoolingBoundary boundary{initialSurfaceTemperatureKelvin,
        material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, initialSurfaceTemperatureKelvin, 0.0)};
    double currentSeconds = 0.0;
    double nextStepLimitSeconds = firstStepSeconds;
    std::vector<MixtureCoolingIteration> iteration(shells.size());
    while (currentSeconds < elapsedSeconds) {
        if (prepareStep != nullptr) {
            prepareStep(shells, boundary.temperatureKelvin);
        }
        double step = std::min({elapsedSeconds - currentSeconds, nextStepLimitSeconds,
            std::max(firstStepSeconds, currentSeconds * stepGrowth)});
        std::optional<double> nextSurface;
        while (currentSeconds + step > currentSeconds) {
            nextSurface = advanceMixtureRadialCooling(enthalpyTable, shells, iteration, surfaceResistance, emissivity, step);
            if (nextSurface) {
                break;
            }
            // Shorten the step if the linear phase branches cannot resolve the nonlinear balance.
            step *= 0.5;
        }
        if (!nextSurface) {
            return std::nullopt;
        }
        boundary.temperatureKelvin = *nextSurface;
        boundary.radiativeFluxWattsPerSquareMeter =
            material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, *nextSurface, 0.0);
        boundary.emittedJoulesPerSquareMeter += step * boundary.radiativeFluxWattsPerSquareMeter;
        currentSeconds += step;
        nextStepLimitSeconds = step * (1.0 + stepGrowth);
        if (observeStep) observeStep(shells, boundary.temperatureKelvin, currentSeconds);
    }
    return boundary;
}

} // namespace derivean::simulation::mixtureRadialCooling
