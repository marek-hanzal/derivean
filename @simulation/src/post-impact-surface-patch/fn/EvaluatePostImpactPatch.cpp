#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

#include "coupled-brittle-section/fn/EvaluateCoupledBrittleSection.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/IntegratePostImpactRadialCooling.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-lid-fracture/fn/MeasurePostImpactLidFractureLoading.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"
#include "post-impact-patch-heat/fn/ExchangePostImpactPatchHeat.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"
#include "post-impact-strip-supports/fn/EvaluatePostImpactStripSupports.hpp"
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
    const auto volumeChange = measurePostImpactLidVolumeChange(column.shells, column.surfaceTemperatureKelvin, solidDepth);
    return {column.surfaceTemperatureKelvin, solidDepth, energyLoss, column.radiatedJoulesPerSquareMeter,
        volumeChange.totalCubicMetersPerSquareMeter, volumeChange.solidCoolingCubicMetersPerSquareMeter};
}

[[nodiscard]] LidBondReading sampleLidBond(LidBondReading bond, std::optional<LidBondGeometry> geometry,
    const PostImpactPatchColumn& profile, double solidDepthMeters) {
    if (!geometry || solidDepthMeters < geometry->faceHeightMeters) return bond;
    const bool fractured = bond.fractureAgeSeconds.has_value();
    const double intactTraction = fractured ? measurePostImpactLidLayerStressPascals(
        profile.shells, profile.surfaceTemperatureKelvin, solidDepthMeters, 0.0, geometry->faceHeightMeters) : 0.0;
    bond.openingMeters = measurePostImpactLidBondOpeningMeters(fractured, *geometry, intactTraction);
    return bond;
}

[[nodiscard]] std::optional<PostImpactPatchReadings> evaluateUniformPatch(double elapsedSeconds,
    std::uint32_t samplesPerDoubling, const mixtureRadialCooling::ObserveCoolingStep& observeStep,
    const LidBondReading& bond, std::optional<LidBondGeometry> bondGeometry) {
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
    readings.centerLidBond = sampleLidBond(bond, bondGeometry, profile, column.solidDepthMeters);
    return readings;
}

} // namespace

std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(double elapsedSeconds,
    MantleConvection centerConvection, std::uint32_t samplesPerDoubling, std::optional<LidBondGeometry> bondGeometry) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    LidBondReading bond;
    std::optional<parallelBrittleBonds::ParallelBondReading> strip;
    coupledBrittleSection::CoupledBrittleReading fracture;
    const auto stripNeedsLoad = [&] {
        return bondGeometry && (!strip || !strip->failureAgeSeconds[0] || !strip->failureAgeSeconds[1]);
    };
    const auto tractionAt = [&](auto shells, double surfaceTemperatureKelvin) -> std::optional<double> {
        const double solidDepth = measurePostImpactSolidDepthMeters(shells, surfaceTemperatureKelvin);
        if (solidDepth < bondGeometry->faceHeightMeters) return std::nullopt;
        return measurePostImpactLidLayerStressPascals(shells, surfaceTemperatureKelvin, solidDepth, 0.0, bondGeometry->faceHeightMeters);
    };
    mixtureRadialCooling::ObserveCoolingStep observeStep;
    if (bondGeometry) {
        if (!std::isfinite(bondGeometry->centerSpacingMeters) || bondGeometry->centerSpacingMeters <= 0.0 ||
            !std::isfinite(bondGeometry->faceHeightMeters) || bondGeometry->faceHeightMeters <= 0.0) {
            return std::nullopt;
        }
        observeStep = [&](auto shells, double surfaceTemperatureKelvin, double ageSeconds) {
            if (bond.fractureAgeSeconds) return;
            const auto traction = tractionAt(shells, surfaceTemperatureKelvin);
            bond = traction ? evaluatePostImpactLidBond(bond, *bondGeometry, *traction, ageSeconds) : LidBondReading{};
        };
    }
    if (centerConvection == MantleConvection::Enabled || elapsedSeconds == 0.0) {
        return evaluateUniformPatch(elapsedSeconds, samplesPerDoubling, observeStep, bond, bondGeometry);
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
    bool sampledThroughQuery = false;
    while (currentSeconds < elapsedSeconds) {
        const double remainingSeconds = elapsedSeconds - currentSeconds;
        const double scheduledStep = std::min(nextStepLimitSeconds, std::max(setup->firstStepSeconds, currentSeconds * setup->stepGrowth));
        const bool samplingStrip = stripNeedsLoad() && !sampledThroughQuery;
        const bool samplingFracture = bondGeometry && !sampledThroughQuery &&
            (!fracture.contacts[0].fractureAgeSeconds || !fracture.contacts[1].fractureAgeSeconds);
        double step = scheduledStep;
        if (scheduledStep > remainingSeconds && !(samplingStrip && strip)) {
            sampledThroughQuery = true;
            step = remainingSeconds;
        }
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
                    if (step > remainingSeconds) {
                        // The support fixture interpolates the next load. The coupled crack advances
                        // only at full sample ages. Solve the partial step for the observed temperature.
                        if (samplingStrip && strip) {
                            if (const auto traction = tractionAt(center.trial, *centerSurface)) {
                                strip = evaluatePostImpactStripSupports(strip, *bondGeometry, *traction,
                                    elapsedSeconds, remainingSeconds / step);
                            }
                        }
                        sampledThroughQuery = true;
                        step = remainingSeconds;
                        continue;
                    }
                    publish(center, *centerSurface, step);
                    publish(sides, *sideSurface, step);
                    publish(corners, *cornerSurface, step);
                    integratedHeat.centerToSideJoulesPerSquareMeter += exchanged->centerToSideJoulesPerSquareMeter;
                    integratedHeat.sideToCornerJoulesPerSquareMeter += exchanged->sideToCornerJoulesPerSquareMeter;
                    currentSeconds += step;
                    const bool sampleStrip = samplingStrip && !sampledThroughQuery;
                    if (bondGeometry && (!bond.fractureAgeSeconds || sampleStrip)) {
                        const auto traction = tractionAt(center.shells, center.surfaceTemperatureKelvin);
                        if (!bond.fractureAgeSeconds) {
                            bond = traction ? evaluatePostImpactLidBond(bond, *bondGeometry, *traction, currentSeconds) : LidBondReading{};
                        }
                        if (sampleStrip && traction) strip = evaluatePostImpactStripSupports(strip, *bondGeometry, *traction, currentSeconds);
                    }
                    if (samplingFracture && !sampledThroughQuery) {
                        const double solidDepth = measurePostImpactSolidDepthMeters(center.shells, center.surfaceTemperatureKelvin);
                        if (const auto loading = measurePostImpactLidFractureLoading(center.shells, center.surfaceTemperatureKelvin,
                                solidDepth, *bondGeometry)) {
                            fracture = coupledBrittleSection::advanceCoupledBrittleSection(fracture, loading->section,
                                loading->intactForcesNewtons, currentSeconds);
                        }
                    }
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
        measurePostImpactLidStress(center.shells, center.surfaceTemperatureKelvin, centerReadings.solidDepthMeters),
        sampleLidBond(bond, bondGeometry, center, centerReadings.solidDepthMeters), strip};
    if (bondGeometry) {
        if (!strip && centerReadings.solidDepthMeters >= bondGeometry->faceHeightMeters) {
            const double traction = measurePostImpactLidLayerStressPascals(center.shells, center.surfaceTemperatureKelvin,
                centerReadings.solidDepthMeters, 0.0, bondGeometry->faceHeightMeters);
            readings.centerStripSupports = sampleIntactPostImpactStripSupports(*bondGeometry, traction, elapsedSeconds);
        }
        if (const auto loading = measurePostImpactLidFractureLoading(center.shells, center.surfaceTemperatureKelvin,
                centerReadings.solidDepthMeters, *bondGeometry)) {
            readings.centerLidFracture = coupledBrittleSection::sampleCoupledBrittleSection(fracture, loading->section,
                loading->intactForcesNewtons);
        }
    }
    for (const auto& column : readings.columns) {
        readings.energyResidualJoulesPerSquareMeter += column.radiatedEnergyJoulesPerSquareMeter -
            column.storedEnergyLossJoulesPerSquareMeter;
    }
    return readings;
}

} // namespace derivean::simulation::postImpact
