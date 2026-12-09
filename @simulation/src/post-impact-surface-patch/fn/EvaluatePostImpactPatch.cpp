#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

#include "cooling-schedule/fn/SampleCoolingSchedule.hpp"
#include "coupled-brittle-section/fn/EvaluateCoupledBrittleSection.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-convective-step/fn/AdvancePostImpactColumnCooling.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-cooling/fn/SamplePostImpactRadialFrame.hpp"
#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-lid-bond/fn/SamplePostImpactLidBond.hpp"
#include "post-impact-lid-fracture/fn/MeasurePostImpactLidFractureLoading.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"
#include "post-impact-patch-heat/fn/ExchangePostImpactPatchHeat.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"
#include "post-impact-strip-supports/fn/EvaluatePostImpactStripSupports.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] PostImpactColumnReadings measureColumn(std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double radiatedJoulesPerSquareMeter) noexcept {
    double energyLoss = 0.0;
    for (const auto& shell : shells) energyLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, surfaceTemperatureKelvin);
    const auto volumeChange = measurePostImpactLidVolumeChange(shells, surfaceTemperatureKelvin, solidDepth);
    return {surfaceTemperatureKelvin, solidDepth, energyLoss, radiatedJoulesPerSquareMeter,
        volumeChange.totalCubicMetersPerSquareMeter, volumeChange.solidCoolingCubicMetersPerSquareMeter};
}

[[nodiscard]] PostImpactPatchReadings measureUniform(
    const PostImpactRadialFrame& frame, std::optional<LidBondGeometry> geometry) {
    const auto surface = frame.boundary.temperatureKelvin;
    const auto column = measureColumn(frame.shells, surface, frame.boundary.emittedJoulesPerSquareMeter);
    PostImpactPatchReadings readings{};
    readings.columns.fill(column);
    readings.energyResidualJoulesPerSquareMeter = readings.columns.size() *
        (column.radiatedEnergyJoulesPerSquareMeter - column.storedEnergyLossJoulesPerSquareMeter);
    readings.centerLidStress = measurePostImpactLidStress(frame.shells, surface, column.solidDepthMeters);
    readings.centerLidBond = samplePostImpactLidBond(frame.bond, frame.shells, surface, column.solidDepthMeters, geometry);
    return readings;
}

// Build the rich shell view only for the existing stress and relief readers.
[[nodiscard]] std::span<const mixtureRadialCooling::MixtureCoolingShell> readPatchColumn(
    PostImpactPatchSession& session, const PostImpactPatchColumn& column) noexcept {
    for (std::size_t shell = 0; shell < column.shells.size(); ++shell) {
        const auto& compact = column.shells[shell];
        auto& reading = session.readingShells[shell];
        reading.equilibrium = compact.equilibrium;
        reading.enthalpyChangeJoulesPerSquareMeter = compact.enthalpyChangeJoulesPerSquareMeter;
    }
    return session.readingShells;
}

[[nodiscard]] PostImpactPatchReadings measurePatch(PostImpactPatchSession& session, const PostImpactPatchFrame& frame,
    std::optional<LidBondGeometry> geometry, double elapsedSeconds) {
    const auto columnReading = [&](std::size_t index) {
        const auto& column = frame.columns[index];
        return measureColumn(readPatchColumn(session, column), column.surfaceTemperatureKelvin, column.radiatedJoulesPerSquareMeter);
    };
    const auto side = columnReading(1);
    const auto corner = columnReading(2);
    const auto& center = frame.columns[0];
    const auto centerShells = readPatchColumn(session, center);
    const double surface = center.surfaceTemperatureKelvin;
    const auto centerReading = measureColumn(centerShells, surface, center.radiatedJoulesPerSquareMeter);
    const double solidDepth = centerReading.solidDepthMeters;
    PostImpactPatchReadings readings{{corner, side, corner, side, centerReading, side, corner, side, corner},
        4.0 * frame.integratedHeat.centerToSideJoulesPerSquareMeter,
        8.0 * frame.integratedHeat.sideToCornerJoulesPerSquareMeter, 0.0,
        measurePostImpactLidStress(centerShells, surface, solidDepth),
        samplePostImpactLidBond(frame.bond, centerShells, surface, solidDepth, geometry), frame.strip};
    if (geometry) {
        if (!frame.strip) {
            if (const auto traction = measurePostImpactLidBondTraction(centerShells, surface, solidDepth, *geometry)) {
                readings.centerStripSupports = sampleIntactPostImpactStripSupports(*geometry, *traction, elapsedSeconds);
            }
        }
        if (const auto loading = measurePostImpactLidFractureLoading(centerShells, surface, solidDepth, *geometry)) {
            readings.centerLidFracture = coupledBrittleSection::sampleCoupledBrittleSection(
                frame.fracture, loading->section, loading->intactForcesNewtons);
        }
    }
    for (const auto& column : readings.columns) {
        readings.energyResidualJoulesPerSquareMeter += column.radiatedEnergyJoulesPerSquareMeter - column.storedEnergyLossJoulesPerSquareMeter;
    }
    return readings;
}

[[nodiscard]] bool advanceThermalTrial(PostImpactPatchSession& session, const PostImpactPatchFrame& current,
    PostImpactPatchFrame& trial, double step, double startAgeSeconds, double convectionDecisionStepSeconds, ParallelExecutor executor) {
    trial = current;
    auto& columns = trial.columns;
    const auto exchanged = exchangePostImpactPatchHeat(session.setup.enthalpyTable, session.setup.shells,
        {columns[0].shells, columns[1].shells, columns[2].shells}, step);
    if (!exchanged) return false;
    std::array<bool, 3> advanced{};
    std::array<bool, advanced.size()> usedSplit{};
    const bool allowSplit = current.allowSplitConvection ||
        maySplitPostImpactConvection(session.setup, startAgeSeconds, convectionDecisionStepSeconds);
    auto advanceColumn = [&](std::size_t index) noexcept {
        auto& column = columns[index];
        if (index != 0U) preparePostImpactConvection(session.setup.shells, column.shells, column.surfaceTemperatureKelvin);
        const auto temperature = advancePostImpactColumnCooling(session.setup, session.setup.shells, column.shells,
            session.scratch[index], session.initialEnthalpy, step, 0.0, allowSplit, usedSplit[index]);
        if (!temperature) return;
        column.surfaceTemperatureKelvin = *temperature;
        column.radiatedJoulesPerSquareMeter += step *
            material::computeRadiativeHeatFluxWattsPerSquareMeter(bareSurfaceEmissivity, *temperature, 0.0);
        advanced[index] = true;
    };
    if (executor.dispatch) {
        executor.dispatch(executor.context, columns.size(), [](void* context, std::size_t index, std::size_t) noexcept {
            (*static_cast<decltype(advanceColumn)*>(context))(index);
        }, &advanceColumn);
    } else {
        for (std::size_t index = 0; index < columns.size(); ++index) advanceColumn(index);
    }
    if (!advanced[0] || !advanced[1] || !advanced[2]) return false;
    trial.allowSplitConvection = current.allowSplitConvection || std::ranges::any_of(usedSplit, [](bool used) { return used; });
    trial.integratedHeat.centerToSideJoulesPerSquareMeter += exchanged->centerToSideJoulesPerSquareMeter;
    trial.integratedHeat.sideToCornerJoulesPerSquareMeter += exchanged->sideToCornerJoulesPerSquareMeter;
    return true;
}

[[nodiscard]] bool stripNeedsLoad(const PostImpactPatchFrame& frame) noexcept {
    return !frame.strip || !frame.strip->failureAgeSeconds[0] || !frame.strip->failureAgeSeconds[1];
}

void advancePatchHistory(PostImpactPatchSession& session, PostImpactPatchFrame& trial, LidBondGeometry geometry, double age, bool sampling) {
    const auto& center = trial.columns[0];
    const double surface = center.surfaceTemperatureKelvin;
    const bool updateFracture = !sampling &&
        (!trial.fracture.contacts[0].fractureAgeSeconds || !trial.fracture.contacts[1].fractureAgeSeconds);
    const bool updateStrip = !sampling && stripNeedsLoad(trial);
    if (trial.bond.fractureAgeSeconds && !updateStrip && !updateFracture) return;
    const auto centerShells = readPatchColumn(session, center);
    const double solidDepth = measurePostImpactSolidDepthMeters(centerShells, surface);
    const auto traction = measurePostImpactLidBondTraction(centerShells, surface, solidDepth, geometry);
    if (!trial.bond.fractureAgeSeconds) {
        trial.bond = traction ? evaluatePostImpactLidBond(trial.bond, geometry, *traction, age) : LidBondReading{};
    }
    if (updateStrip && traction) trial.strip = evaluatePostImpactStripSupports(trial.strip, geometry, *traction, age);
    if (updateFracture) {
        if (const auto loading = measurePostImpactLidFractureLoading(centerShells, surface, solidDepth, geometry)) {
            trial.fracture = coupledBrittleSection::advanceCoupledBrittleSection(trial.fracture, loading->section,
                loading->intactForcesNewtons, age);
        }
    }
}

[[nodiscard]] bool advancePatchTrial(PostImpactPatchSession& session, const PostImpactPatchFrame& current,
    PostImpactPatchFrame& trial, double step, double age, double scheduledStep, bool sampling,
    std::stop_token stop, ParallelExecutor executor) {
    auto sampledStrip = current.strip;
    if (sampling && session.bondGeometry && current.strip && stripNeedsLoad(current)) {
        // Interpolate an existing support history against the next accepted thermal sample.
        // Leave the interpolated reading on the query path only.
        for (double lookahead = scheduledStep; lookahead > step && !stop.stop_requested(); lookahead *= 0.5) {
            if (!advanceThermalTrial(session, current, trial, lookahead, age, lookahead, executor)) continue;
            const auto& center = trial.columns[0];
            const auto centerShells = readPatchColumn(session, center);
            const double depth = measurePostImpactSolidDepthMeters(centerShells, center.surfaceTemperatureKelvin);
            if (const auto traction = measurePostImpactLidBondTraction(centerShells,
                    center.surfaceTemperatureKelvin, depth, *session.bondGeometry)) {
                sampledStrip = evaluatePostImpactStripSupports(current.strip, *session.bondGeometry, *traction, age + step, step / lookahead);
            }
            break;
        }
    }
    if (stop.stop_requested() || !advanceThermalTrial(session, current, trial, step, age, sampling ? scheduledStep : step, executor)) return false;
    trial.strip = sampledStrip;
    if (session.bondGeometry) advancePatchHistory(session, trial, *session.bondGeometry, age + step, sampling);
    return true;
}

} // namespace

std::optional<PostImpactPatchSession> buildPostImpactPatchSession(
    MantleConvection centerConvection, std::uint32_t samplesPerDoubling, std::optional<LidBondGeometry> geometry,
    PostImpactPhaseLaw phaseLaw) {
    if (geometry && !validLidBondGeometry(*geometry)) return std::nullopt;
    PostImpactPatchSession session{};
    session.phaseLaw = phaseLaw;
    session.bondGeometry = geometry;
    if (centerConvection == MantleConvection::Enabled) {
        session.uniform = buildPostImpactRadialSession(samplesPerDoubling, bareSurfaceEmissivity, centerConvection, geometry, phaseLaw);
        return session.uniform ? std::optional{std::move(session)} : std::nullopt;
    }
    auto setup = buildPostImpactCoolingSetup(samplesPerDoubling, phaseLaw);
    if (!setup) return std::nullopt;
    initializeMantleAdiabat(setup->shells);
    PostImpactPatchColumn initial{{}, mantlePotentialTemperatureKelvin};
    initial.shells.reserve(setup->shells.size());
    session.initialEnthalpy.reserve(setup->shells.size());
    for (const auto& shell : setup->shells) {
        initial.shells.push_back({shell.enthalpyChangeJoulesPerSquareMeter, shell.equilibrium,
            shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin});
        session.initialEnthalpy.push_back(shell.initialEnthalpyJoulesPerSquareMeter);
    }
    session.readingShells = setup->shells;
    session.confirmed.columns.fill(initial);
    session.trial = session.confirmed;
    session.cursor.nextStepLimitSeconds = setup->firstStepSeconds;
    session.setup = std::move(*setup);
    for (auto& scratch : session.scratch) scratch.resize(initial.shells.size());
    return session;
}

std::optional<PostImpactPatchReadings> samplePostImpactPatch(
    PostImpactPatchSession& session, double elapsedSeconds, std::stop_token stop, ParallelExecutor executor) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    if (session.uniform) {
        return samplePostImpactRadialFrame(*session.uniform, elapsedSeconds,
            [&](const auto& frame, double) { return measureUniform(frame, session.bondGeometry); }, stop);
    }
    return sampleCoolingSchedule(session.cursor, session.confirmed, session.trial, elapsedSeconds,
        session.setup.firstStepSeconds, session.setup.stepGrowth,
        [&](const auto& current, auto& trial, double step, double age, double scheduled, bool sampling) {
            return advancePatchTrial(session, current, trial, step, age, scheduled, sampling, stop, executor);
        }, [&](const auto& frame, double age) { return measurePatch(session, frame, session.bondGeometry, age); }, stop);
}

std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(double elapsedSeconds,
    MantleConvection centerConvection, std::uint32_t samplesPerDoubling, std::optional<LidBondGeometry> geometry) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    auto session = buildPostImpactPatchSession(centerConvection, samplesPerDoubling, geometry);
    return session ? samplePostImpactPatch(*session, elapsedSeconds) : std::nullopt;
}

} // namespace derivean::simulation::postImpact
