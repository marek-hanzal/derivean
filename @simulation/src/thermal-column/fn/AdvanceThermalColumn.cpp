#include "thermal-column/fn/AdvanceThermalColumn.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::thermalColumn {

namespace {

using radialCooling::RadialThermalShell;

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

std::optional<double> advanceThermalColumn(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double surfaceResistance,
    double stepSeconds
) noexcept {
    if (shells.empty()) {
        return std::nullopt;
    }
    const double latentSlope = phaseChange::computeLatentEnthalpySlopeRatio(
        sphere.specificHeatCapacityJoulesPerKilogramKelvin, sphere.phaseChange
    );
    if (!std::isfinite(latentSlope) || latentSlope < 0.0) {
        return std::nullopt;
    }
    constexpr int significandBits = std::numeric_limits<double>::digits;
    // The phase tangent contracts by at most the latent slope. In twice the significand width,
    // a contraction of sqrt(1/2) reduces error by one full significand.
    const bool usePhaseTangent = latentSlope <= std::sqrt(0.5);
    // The midpoint tangent contracts by at most slope / (2 + slope), including at phase crossings.
    const double estimatedIterations = usePhaseTangent ? 0.0 :
        std::ceil((significandBits * std::numbers::ln2) / std::log1p(2.0 / latentSlope));
    if (!(estimatedIterations < static_cast<double>(std::numeric_limits<int>::max()))) {
        return std::nullopt;
    }
    const int maximumIterations = std::max(2 * significandBits, static_cast<int>(estimatedIterations));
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
        const bool partiallyMolten = shell.temperatureDropKelvin > dropAtLiquidus &&
            shell.temperatureDropKelvin < dropAtSolidus;
        shell.latentCapacityRatio = usePhaseTangent ? (partiallyMolten ? latentSlope : 0.0) : latentSlope / 2.0;
    }
    prepareHeatTransferFactors(shells, stepSeconds);
    auto& surfaceShell = shells.front();
    const double surfaceResponse = stepSeconds / surfaceShell.heatCapacityJoulesPerSquareMeterKelvin *
        surfaceShell.inverseDiagonal;

    // Allow numerical roundoff in the iterated enthalpy correction.
    constexpr double updateTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    for (int iteration = 0; iteration < maximumIterations; ++iteration) {
        double inwardDropKelvin = 0.0;
        for (auto shell = shells.rbegin(); shell != shells.rend(); ++shell) {
            const double rightHandSide = (1.0 + shell->latentCapacityRatio) * shell->previousTemperatureDropKelvin +
                shell->laggedCorrectionKelvin;
            shell->unforcedDropKelvin = shell->inverseDiagonal * rightHandSide + shell->inwardWeight * inwardDropKelvin;
            inwardDropKelvin = shell->unforcedDropKelvin;
        }

        const double availableTemperatureKelvin = sphere.initialTemperatureKelvin - surfaceShell.unforcedDropKelvin;
        const auto surfaceTemperatureKelvin = radiatingSurface::solveRadiatingSurfaceTemperature(
            availableTemperatureKelvin, surfaceResponse + surfaceResistance, sphere.emissivity
        );
        if (!surfaceTemperatureKelvin) {
            return std::nullopt;
        }
        const double surfaceRadiation = material::computeRadiativeHeatFluxWattsPerSquareMeter(
            sphere.emissivity, *surfaceTemperatureKelvin, 0.0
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

} // namespace derivean::simulation::thermalColumn
