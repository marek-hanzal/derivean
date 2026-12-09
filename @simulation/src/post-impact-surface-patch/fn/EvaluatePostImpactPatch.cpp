#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/IntegratePostImpactRadialCooling.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"
#include "post-impact-patch-heat/fn/ExchangePostImpactPatchHeat.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchColumn.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] PostImpactColumnReadings measureColumn(const PostImpactPatchColumn& column) noexcept {
    double energyLoss = 0.0;
    for (const auto& shell : column.shells) energyLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
    const double solidDepth = measurePostImpactSolidDepthMeters(column.shells, column.surfaceTemperatureKelvin);
    return {column.surfaceTemperatureKelvin, solidDepth, energyLoss, column.radiatedJoulesPerSquareMeter,
        measurePostImpactVolumeChangeCubicMetersPerSquareMeter(solidDepth)};
}

[[nodiscard]] std::optional<PostImpactPatchReadings> evaluateUniformPatch(double elapsedSeconds,
    std::uint32_t samplesPerDoubling, const mixtureRadialCooling::ObserveCoolingStep& observeStep) {
    auto setup = buildPostImpactCoolingSetup(samplesPerDoubling);
    if (!setup) return std::nullopt;
    const auto boundary = integratePostImpactRadialCooling(
        *setup, elapsedSeconds, bareSurfaceEmissivity, MantleConvection::Enabled, observeStep);
    if (!boundary) return std::nullopt;
    const PostImpactPatchColumn profile{std::move(setup->shells), {}, boundary->temperatureKelvin, boundary->emittedJoulesPerSquareMeter};
    const auto column = measureColumn(profile);
    PostImpactPatchReadings readings{};
    readings.columns.fill(column);
    readings.energyResidualJoulesPerSquareMeter = readings.columns.size() *
        (column.radiatedEnergyJoulesPerSquareMeter - column.storedEnergyLossJoulesPerSquareMeter);
    readings.centerLidStress = measurePostImpactLidStress(profile.shells, profile.surfaceTemperatureKelvin, column.solidDepthMeters);
    return readings;
}

} // namespace

std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(double elapsedSeconds,
    MantleConvection centerConvection, std::uint32_t samplesPerDoubling, std::optional<LidBondGeometry> bondGeometry) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    LidBondReading bond;
    mixtureRadialCooling::ObserveCoolingStep observeStep;
    if (bondGeometry) {
        if (!std::isfinite(bondGeometry->centerSpacingMeters) || bondGeometry->centerSpacingMeters <= 0.0 ||
            !std::isfinite(bondGeometry->faceHeightMeters) || bondGeometry->faceHeightMeters <= 0.0) {
            return std::nullopt;
        }
        observeStep = [&](auto shells, double surfaceTemperatureKelvin, double ageSeconds) {
            if (!bond.fractureAgeSeconds) {
                bond = evaluatePostImpactLidBond(bond, *bondGeometry, shells, surfaceTemperatureKelvin, ageSeconds);
            }
        };
    }
    if (centerConvection == MantleConvection::Enabled || elapsedSeconds == 0.0) {
        auto result = evaluateUniformPatch(elapsedSeconds, samplesPerDoubling, observeStep);
        if (result) result->centerLidBond = bond;
        return result;
    }
    const auto setup = buildPostImpactCoolingSetup(samplesPerDoubling);
    if (!setup) return std::nullopt;
    const auto initial = [&] {
        PostImpactPatchColumn column{setup->shells, setup->shells, mantlePotentialTemperatureKelvin};
        initializeMantleAdiabat(column.shells);
        return column;
    }();
    auto center = initial;
    auto sides = initial;
    auto corners = initial;
    std::vector<mixtureRadialCooling::MixtureCoolingIteration> iteration(initial.shells.size());
    const auto advance = [&](auto& column, double step) {
        return mixtureRadialCooling::advanceMixtureRadialCooling(setup->enthalpyTable, column.trial,
            iteration, setup->surfaceResistance, bareSurfaceEmissivity, step);
    };
    const auto publish = [](auto& column, double temperature, double step) {
        column.shells.swap(column.trial);
        column.surfaceTemperatureKelvin = temperature;
        column.radiatedJoulesPerSquareMeter += step *
            material::computeRadiativeHeatFluxWattsPerSquareMeter(bareSurfaceEmissivity, temperature, 0.0);
    };

    double currentSeconds = 0.0;
    double nextStepLimitSeconds = setup->firstStepSeconds;
    PatchFaceHeat integratedHeat;
    while (currentSeconds < elapsedSeconds) {
        double step = std::min({elapsedSeconds - currentSeconds, nextStepLimitSeconds,
            std::max(setup->firstStepSeconds, currentSeconds * setup->stepGrowth)});
        bool accepted = false;
        while (currentSeconds + step > currentSeconds) {
            center.trial = center.shells;
            sides.trial = sides.shells;
            corners.trial = corners.shells;
            const auto exchanged = exchangePostImpactPatchHeat(setup->enthalpyTable, center.trial, sides.trial, corners.trial, step);
            if (exchanged) {
                preparePostImpactConvection(sides.trial, sides.surfaceTemperatureKelvin);
                preparePostImpactConvection(corners.trial, corners.surfaceTemperatureKelvin);
                const auto centerSurface = advance(center, step);
                const auto sideSurface = centerSurface ? advance(sides, step) : std::nullopt;
                const auto cornerSurface = sideSurface ? advance(corners, step) : std::nullopt;
                if (centerSurface && sideSurface && cornerSurface) {
                    publish(center, *centerSurface, step);
                    publish(sides, *sideSurface, step);
                    publish(corners, *cornerSurface, step);
                    integratedHeat.centerToSideJoulesPerSquareMeter += exchanged->centerToSideJoulesPerSquareMeter;
                    integratedHeat.sideToCornerJoulesPerSquareMeter += exchanged->sideToCornerJoulesPerSquareMeter;
                    currentSeconds += step;
                    if (observeStep) observeStep(center.shells, center.surfaceTemperatureKelvin, currentSeconds);
                    // If the previous solve forced a smaller step, grow back on the
                    // same logarithmic cadence instead of repeating the failed trial.
                    nextStepLimitSeconds = step * (1.0 + setup->stepGrowth);
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if (!accepted) return std::nullopt;
    }
    const auto centerReadings = measureColumn(center);
    const auto sideReadings = measureColumn(sides);
    const auto cornerReadings = measureColumn(corners);
    PostImpactPatchReadings readings{{cornerReadings, sideReadings, cornerReadings,
        sideReadings, centerReadings, sideReadings, cornerReadings, sideReadings, cornerReadings},
        4.0 * integratedHeat.centerToSideJoulesPerSquareMeter, 8.0 * integratedHeat.sideToCornerJoulesPerSquareMeter, 0.0,
        measurePostImpactLidStress(center.shells, center.surfaceTemperatureKelvin, centerReadings.solidDepthMeters), bond};
    for (const auto& column : readings.columns) {
        readings.energyResidualJoulesPerSquareMeter += column.radiatedEnergyJoulesPerSquareMeter -
            column.storedEnergyLossJoulesPerSquareMeter;
    }
    return readings;
}

} // namespace derivean::simulation::postImpact
