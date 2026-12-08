#include "radial-cooling/fn/AdvanceRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"

#include <cmath>
#include <limits>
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

double inwardHeatConductance(const RadialThermalShell& shell) noexcept {
    return shell.inwardConductanceWattsPerSquareMeterKelvin + shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin;
}

void prepareHeatTransferFactors(std::span<RadialThermalShell> shells, double stepSeconds) noexcept {
    double inwardUncoupledFraction = 1.0;
    for (std::size_t shellIndex = shells.size(); shellIndex > 0U; --shellIndex) {
        auto& shell = shells[shellIndex - 1U];
        const double stepOverCapacity = stepSeconds / shell.heatCapacityJoulesPerSquareMeterKelvin;
        const double inwardTransfer = inwardHeatConductance(shell) * stepOverCapacity;
        const double outwardTransfer = shellIndex > 1U
            ? inwardHeatConductance(shells[shellIndex - 2U]) * stepOverCapacity : 0.0;
        const double uncoupledDiagonal = 1.0 + shell.latentCapacityRatio + inwardTransfer * inwardUncoupledFraction;
        shell.inverseDiagonal = 1.0 / (uncoupledDiagonal + outwardTransfer);
        shell.inwardWeight = inwardTransfer * shell.inverseDiagonal;
        shell.outwardWeight = outwardTransfer * shell.inverseDiagonal;
        // Evaluate 1 - outwardWeight without cancelling when conduction dominates storage.
        inwardUncoupledFraction = uncoupledDiagonal * shell.inverseDiagonal;
    }
}

} // namespace

std::optional<double> advanceRadialCooling(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double stepSeconds
) noexcept {
    const double latentSlope = phaseChange::computeLatentEnthalpySlopeRatio(
        sphere.specificHeatCapacityJoulesPerKilogramKelvin, sphere.phaseChange
    );
    const auto latentLoss = [&](double temperatureDropKelvin) {
        return phaseChange::computeLatentEnthalpyLossEquivalentKelvin(
            sphere.initialTemperatureKelvin, temperatureDropKelvin, latentSlope, sphere.phaseChange
        );
    };
    const double dropAtLiquidus = sphere.initialTemperatureKelvin - sphere.phaseChange.liquidusKelvin;
    const double dropAtSolidus = sphere.initialTemperatureKelvin - sphere.phaseChange.solidusKelvin;
    for (auto& shell : shells) {
        shell.previousTemperatureDropKelvin = shell.temperatureDropKelvin;
        shell.previousLatentLossEquivalentKelvin = latentLoss(shell.temperatureDropKelvin);
        shell.laggedCorrectionKelvin = 0.0;
        // For the reference material, a fixed tangent is exact within the current phase and
        // contracts even across phase boundaries. Larger latent slopes use the midpoint slope.
        const bool partiallyMolten = shell.temperatureDropKelvin > dropAtLiquidus &&
            shell.temperatureDropKelvin < dropAtSolidus;
        shell.latentCapacityRatio = latentSlope < 1.0 ? (partiallyMolten ? latentSlope : 0.0) : latentSlope / 2.0;
    }
    prepareHeatTransferFactors(shells, stepSeconds);
    auto& surfaceShell = shells.front();
    const double midpointRadiusRatio = 1.0 - surfaceShell.midpointDepthMeters / sphere.radiusMeters;
    const double surfaceResistance = surfaceShell.midpointDepthMeters /
        (sphere.thermalConductivityWattsPerMeterKelvin * midpointRadiusRatio);
    const double surfaceResponse = stepSeconds / surfaceShell.heatCapacityJoulesPerSquareMeterKelvin *
        surfaceShell.inverseDiagonal;

    // Numerical roundoff allowance and a failure bound. The reference material contracts by at most
    // 0.577 per iteration, so twice the significand width comfortably brackets convergence.
    constexpr double updateTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    constexpr int maximumIterations = 2 * std::numeric_limits<double>::digits;
    for (int iteration = 0; iteration < maximumIterations; ++iteration) {
        double inwardDropKelvin = 0.0;
        for (auto shell = shells.rbegin(); shell != shells.rend(); ++shell) {
            const double rightHandSide = (1.0 + shell->latentCapacityRatio) * shell->previousTemperatureDropKelvin +
                shell->laggedCorrectionKelvin;
            shell->unforcedDropKelvin = shell->inverseDiagonal * rightHandSide + shell->inwardWeight * inwardDropKelvin;
            inwardDropKelvin = shell->unforcedDropKelvin;
        }

        const double availableTemperatureKelvin = sphere.initialTemperatureKelvin - surfaceShell.unforcedDropKelvin;
        if (!std::isfinite(availableTemperatureKelvin) || availableTemperatureKelvin < 0.0) {
            return std::nullopt;
        }
        const double surfaceTemperatureKelvin = solveSurfaceTemperature(
            availableTemperatureKelvin, surfaceResponse + surfaceResistance, sphere.emissivity
        );
        const double surfaceRadiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
            sphere.emissivity, surfaceTemperatureKelvin, 0.0
        );
        bool converged = true;
        const auto updateShell = [&](RadialThermalShell& shell, double outwardContributionKelvin) {
            const double newDropKelvin = shell.unforcedDropKelvin + outwardContributionKelvin;
            const double nextCorrectionKelvin = shell.latentCapacityRatio * (newDropKelvin - shell.previousTemperatureDropKelvin) -
                (latentLoss(newDropKelvin) - shell.previousLatentLossEquivalentKelvin);
            converged &= std::abs(nextCorrectionKelvin - shell.laggedCorrectionKelvin) <=
                updateTolerance * std::max(1.0, std::abs(newDropKelvin));
            shell.laggedCorrectionKelvin = nextCorrectionKelvin;
            shell.temperatureDropKelvin = newDropKelvin;
        };
        updateShell(surfaceShell, surfaceResponse * surfaceRadiation);
        double outwardDropKelvin = surfaceShell.temperatureDropKelvin;
        for (auto& shell : shells.subspan(1)) {
            updateShell(shell, shell.outwardWeight * outwardDropKelvin);
            outwardDropKelvin = shell.temperatureDropKelvin;
        }
        if (converged) {
            return surfaceTemperatureKelvin;
        }
    }
    return std::nullopt;
}

} // namespace derivean::simulation::radialCooling
