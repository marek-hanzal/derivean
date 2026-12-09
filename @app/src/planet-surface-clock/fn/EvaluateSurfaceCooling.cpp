#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"
#include "surface-strip-fixture/constant/SurfaceStripFixtureDimensions.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application {

namespace {

using namespace simulation::postImpact;

[[nodiscard]] std::optional<PostImpactPatchReadings> samplePatch(std::optional<PostImpactPatchSession>& session,
    MantleConvection convection, PostImpactPhaseLaw phaseLaw, double ageSeconds, std::stop_token stop,
    simulation::ParallelExecutor executor = {}) {
    if (!session || session->phaseLaw != phaseLaw) {
        session = buildPostImpactPatchSession(convection, coolingSamplesPerDoubling, surfaceLidBondGeometry, phaseLaw);
    }
    return session ? samplePostImpactPatch(*session, ageSeconds, stop, executor) : std::nullopt;
}

[[nodiscard]] bool samplePlanet(SurfaceCoolingSession& session, double ageSeconds, const SurfaceCoolingRequest& request,
    simulation::ParallelExecutor executor, std::stop_token stop) {
    if (!session.planet || session.planet->origin.impactSeed != request.impactSeed ||
        session.planet->meltCoolingPlan != request.meltCoolingPlan) {
        session.planetReadings.reset();
        session.planet = buildPostImpactPlanetSession(true, request.impactSeed);
        if (session.planet) session.planet->meltCoolingPlan = request.meltCoolingPlan;
    }
    if (!session.planet) return false;
    const auto readings = samplePostImpactPlanetCooling(*session.planet, ageSeconds, executor, stop);
    if (!readings) return false;
    session.planetReadings = readings;
    session.planetReadingAgeSeconds = ageSeconds;
    return true;
}

[[nodiscard]] std::optional<SurfaceCoolingReadings> measureSurfaceReadings(double ageSeconds, MantleConvection centerConvection,
    const PostImpactPatchReadings& patch, const PostImpactColumnReadings& reference,
    const std::optional<PostImpactPlanetCooling>& planet) {
    const auto& singleBond = patch.centerLidBond;
    const auto ledge = evaluatePostImpactLedge(singleBond.contact.has_value(), singleBond.fractureAgeSeconds, ageSeconds,
        surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    const auto& supports = patch.centerStripSupports;
    std::optional<double> releaseAge;
    if (supports && supports->failureAgeSeconds[0] && supports->failureAgeSeconds[1]) {
        releaseAge = std::max(*supports->failureAgeSeconds[0], *supports->failureAgeSeconds[1]);
    }
    constexpr double stripMass = engine::surfaceExplorer::surfaceStripLengthCells *
        engine::surfaceExplorer::surfaceStripWidthCells * surfaceDropVoxelMassKilograms;
    const auto strip = evaluatePostImpactLedge(supports.has_value(), releaseAge, ageSeconds,
        stripMass, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    if (!ledge || !strip) return std::nullopt;
    return SurfaceCoolingReadings{reference.surfaceTemperatureKelvin, patch, centerConvection,
        reference.volumeChangeCubicMetersPerSquareMeter, *ledge, *strip, planet};
}

} // namespace

std::optional<SurfaceCoolingReadings> sampleSurfaceCooling(SurfaceCoolingSession& session,
    SurfaceCoolingRequest request, std::stop_token stop, simulation::ParallelExecutor executor,
    engine::threading::NativeThreadPool* independentWorkers) {
    // Cooling kernels query discrete thermal snapshots by age. Keep the exact clock on the
    // request and reply so sub-frame progress survives rounding at this solver boundary.
    const double ageSeconds = simulation::time::toTotalSeconds(request.clock);
    if (!std::isfinite(ageSeconds) || ageSeconds < 0.0 || stop.stop_requested()) return std::nullopt;
    if (ageSeconds < session.latestRequestedSeconds) session = {};
    session.latestRequestedSeconds = ageSeconds;
    const bool needsPlanet = request.includePlanetCooling &&
        (!session.planetReadings || session.planetReadingAgeSeconds != ageSeconds ||
            session.planetReadings->origin.impactSeed != request.impactSeed ||
            !session.planet || session.planet->meltCoolingPlan != request.meltCoolingPlan);
    const bool conduction = request.centerConvection == MantleConvection::Disabled;
    const auto phaseLaw = request.includePlanetCooling ? PostImpactPhaseLaw::PressureDependent : PostImpactPhaseLaw::ShallowReference;
    std::optional<PostImpactPatchReadings> patch;
    std::optional<PostImpactPatchReadings> reference;

    const auto evaluateLocal = [&] {
        patch = samplePatch(conduction ? session.centerConduction : session.uniform, request.centerConvection,
            phaseLaw, ageSeconds, stop, needsPlanet ? simulation::ParallelExecutor{} : executor);
    };
    const auto evaluateReference = [&] {
        reference = samplePatch(session.uniform, MantleConvection::Enabled, phaseLaw, ageSeconds, stop);
    };
    bool planetReady = !needsPlanet;
    if (independentWorkers && (needsPlanet || conduction)) {
        // The independent local and radial evaluations own disjoint sessions.
        // Wait for their completion even if building the regional trial throws.
        const auto queue = [&](auto&& task) {
            independentWorkers->enqueueBackgroundTask([task] {
                try { task(); } catch (...) { /* A missing reading is a failed request. */ }
            });
        };
        try {
            if (conduction) queue(evaluateReference);
            if (needsPlanet) {
                queue(evaluateLocal);
                planetReady = samplePlanet(session, ageSeconds, request, executor, stop);
            } else {
                evaluateLocal();
            }
        } catch (...) {
            independentWorkers->waitForBackgroundTasks();
            throw;
        }
        independentWorkers->waitForBackgroundTasks();
    } else {
        evaluateLocal();
        if (conduction) evaluateReference();
        if (needsPlanet && patch && !stop.stop_requested()) planetReady = samplePlanet(session, ageSeconds, request, executor, stop);
    }
    if (!patch || (conduction && !reference) || !planetReady || stop.stop_requested()) return std::nullopt;
    return measureSurfaceReadings(ageSeconds, request.centerConvection, *patch, (conduction ? *reference : *patch).columns[postImpactPatchCenterIndex],
        request.includePlanetCooling ? session.planetReadings : std::nullopt);
}

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request);
}

} // namespace derivean::application
