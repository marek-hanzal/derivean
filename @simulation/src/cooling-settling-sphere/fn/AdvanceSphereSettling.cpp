#include "cooling-settling-sphere/fn/AdvanceSphereSettling.hpp"

#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "phase-mobility/fn/ComputeMobileSettlingFlow.hpp"
#include "phase-mobility/fn/ComputeMobileVolumes.hpp"
#include "settling-enthalpy/fn/ComputeSettlingTransfer.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::coolingSettlingSphere {

namespace {

[[nodiscard]] phaseMobility::MobileVolumes mobileVolumes(const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const mixtureRadialCooling::MixtureCoolingShell& shell) noexcept {
    return phaseMobility::computeMobileVolumes(dispersedVolumeFraction(shell, configuration.sphere.material),
        shell.equilibrium, configuration.dispersedEnthalpy, configuration.carrierEnthalpy);
}

} // namespace

double dispersedVolumeFraction(const mixtureRadialCooling::MixtureCoolingShell& shell,
    const dropletSettling::LiquidSettlingProperties& material) noexcept {
    const double dispersedVolume = shell.constituentsPerSquareMeter[0].massKilograms / material.dispersedDensityKilogramsPerCubicMeter;
    const double carrierVolume = shell.constituentsPerSquareMeter[1].massKilograms / material.carrierDensityKilogramsPerCubicMeter;
    return dispersedVolume / (dispersedVolume + carrierVolume);
}

double prepareSphereSettling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration, double surfaceArea,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<CoupledSphereFace> faces
) noexcept {
    const auto& material = configuration.sphere.material;
    double enclosedMassPerArea = 0.0;
    phaseMobility::MobileVolumes innerMobile{};
    double maximumStep = std::numeric_limits<double>::infinity();
    for (std::size_t count = shells.size(); count > 0U; --count) {
        const std::size_t shellIndex = count - 1U;
        const auto& shell = shells[shellIndex];
        auto& outerFace = faces[shellIndex];
        const auto outerMobile = mobileVolumes(configuration, shell);
        // The enclosed inventory is accumulated from the center, where the flux and mass are zero.
        enclosedMassPerArea += shell.constituentsPerSquareMeter[0].massKilograms + shell.constituentsPerSquareMeter[1].massKilograms;
        outerFace.transfer.enclosedMassKilograms = enclosedMassPerArea * surfaceArea;
        if (shellIndex + 1U < shells.size()) {
            auto& innerFace = faces[shellIndex + 1U];
            const auto flow = phaseMobility::computeMobileSettlingFlow(material, innerFace.radiusMeters,
                innerFace.transfer.enclosedMassKilograms, outerMobile, innerMobile);
            innerFace.transfer.inwardRateCubicMetersPerSecond = flow.inwardRateCubicMetersPerSecond;
            innerFace.maximumRateCubicMetersPerSecond = flow.inwardRateCubicMetersPerSecond != 0.0 ?
                flow.maximumRateCubicMetersPerSecond : 0.0;
            const double rate = innerFace.maximumRateCubicMetersPerSecond + faces[shellIndex + 2U].maximumRateCubicMetersPerSecond;
            if (rate > 0.0) {
                maximumStep = std::min(maximumStep, 0.5 * (shells[shellIndex + 1U].volumePerSquareMeter * surfaceArea) / rate);
            }
        }
        innerMobile = outerMobile;
    }
    const double surfaceCellRate = faces[1].maximumRateCubicMetersPerSecond;
    if (surfaceCellRate > 0.0) {
        maximumStep = std::min(maximumStep, 0.5 * (shells.front().volumePerSquareMeter * surfaceArea) / surfaceCellRate);
    }
    return maximumStep;
}

std::optional<double> advanceSphereSettling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, double surfaceArea, double stepSeconds,
    std::span<mixtureRadialCooling::MixtureCoolingShell> trialShells, std::span<CoupledSphereFace> faces
) noexcept {
    const auto& material = configuration.sphere.material;
    auto outerMobile = mobileVolumes(configuration, trialShells.front());
    for (std::size_t faceIndex = 1U; faceIndex < trialShells.size(); ++faceIndex) {
        auto& transfer = faces[faceIndex].transfer;
        const auto& inner = trialShells[faceIndex];
        const auto& outer = trialShells[faceIndex - 1U];
        const auto innerMobile = mobileVolumes(configuration, inner);
        const double moved = phaseMobility::limitMobileTransferCubicMeters(
            stepSeconds * transfer.inwardRateCubicMetersPerSecond, outerMobile, innerMobile,
            outer.volumePerSquareMeter * surfaceArea, inner.volumePerSquareMeter * surfaceArea);
        transfer.inwardVolumeCubicMeters = moved;
        transfer.inwardEnthalpyJoules = moved == 0.0 ? 0.0 : settlingEnthalpy::computeCounterflowEnthalpyJoules(
            configuration, moved, inner.equilibrium, outer.equilibrium);
        outerMobile = innerMobile;
    }

    const double densityContrast = material.dispersedDensityKilogramsPerCubicMeter - material.carrierDensityKilogramsPerCubicMeter;
    double heatPerArea = 0.0;
    for (std::size_t shellIndex = 0; shellIndex < trialShells.size(); ++shellIndex) {
        auto& shell = trialShells[shellIndex];
        const auto& outer = faces[shellIndex];
        const auto& inner = faces[shellIndex + 1U];
        if (inner.transfer.inwardVolumeCubicMeters == 0.0 && outer.transfer.inwardVolumeCubicMeters == 0.0) {
            continue;
        }
        const double density = (shell.constituentsPerSquareMeter[0].massKilograms +
            shell.constituentsPerSquareMeter[1].massKilograms) / shell.volumePerSquareMeter;
        const double heat = settlingEnthalpy::computeShellSettlingHeatJoules(densityContrast, density,
            inner.radiusMeters, outer.radiusMeters, shell.volumePerSquareMeter * surfaceArea, inner.transfer, outer.transfer) / surfaceArea;
        const double dispersedVolumeChange = (outer.transfer.inwardVolumeCubicMeters - inner.transfer.inwardVolumeCubicMeters) / surfaceArea;
        shell.constituentsPerSquareMeter[0].massKilograms += dispersedVolumeChange * material.dispersedDensityKilogramsPerCubicMeter;
        shell.constituentsPerSquareMeter[1].massKilograms -= dispersedVolumeChange * material.carrierDensityKilogramsPerCubicMeter;
        shell.enthalpyChangeJoulesPerSquareMeter +=
            (outer.transfer.inwardEnthalpyJoules - inner.transfer.inwardEnthalpyJoules) / surfaceArea + heat;
        const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(enthalpyTable,
            mixtureCooling::mixtureConstituentMasses(shell.constituentsPerSquareMeter),
            shell.initialEnthalpyJoulesPerSquareMeter + shell.enthalpyChangeJoulesPerSquareMeter,
            shell.equilibrium.upperEnthalpyKnotIndex);
        if (!equilibrium) {
            return std::nullopt;
        }
        shell.equilibrium = *equilibrium;
        heatPerArea += heat;
    }
    return heatPerArea;
}

} // namespace derivean::simulation::coolingSettlingSphere
