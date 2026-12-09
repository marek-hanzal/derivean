#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"
#include "surface-strip-fixture/constant/SurfaceStripFixtureDimensions.hpp"
#include "threading/service/NativeThreadPool.hpp"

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

[[nodiscard]] bool samplePlanet(SurfaceCoolingSession& session, const SurfaceCoolingRequest& request,
    simulation::ParallelExecutor executor, std::stop_token stop) {
    if (!session.planet || session.planet->origin.impactSeed != request.impactSeed ||
        session.planet->meltCoolingPlan != request.meltCoolingPlan) {
        session.planetReadings.reset();
        session.planet = buildPostImpactPlanetSession(true, request.impactSeed);
        if (session.planet) session.planet->meltCoolingPlan = request.meltCoolingPlan;
    }
    if (!session.planet) return false;
    const auto readings = samplePostImpactPlanetCooling(*session.planet, request.seconds, executor, stop);
    if (!readings) return false;
    session.planetReadings = readings;
    session.planetReadingAgeSeconds = request.seconds;
    return true;
}

[[nodiscard]] std::optional<SurfaceCoolingReadings> measureSurfaceReadings(SurfaceCoolingRequest request,
    const PostImpactPatchReadings& patch, const PostImpactColumnReadings& reference,
    const std::optional<PostImpactPlanetCooling>& planet) {
    const auto& singleBond = patch.centerLidBond;
    const auto ledge = evaluatePostImpactLedge(singleBond.contact.has_value(), singleBond.fractureAgeSeconds, request.seconds,
        surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    const auto& supports = patch.centerStripSupports;
    std::optional<double> releaseAge;
    if (supports && supports->failureAgeSeconds[0] && supports->failureAgeSeconds[1]) {
        releaseAge = std::max(*supports->failureAgeSeconds[0], *supports->failureAgeSeconds[1]);
    }
    constexpr double stripMass = engine::surfaceExplorer::surfaceStripLengthCells *
        engine::surfaceExplorer::surfaceStripWidthCells * surfaceDropVoxelMassKilograms;
    const auto strip = evaluatePostImpactLedge(supports.has_value(), releaseAge, request.seconds,
        stripMass, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    if (!ledge || !strip) return std::nullopt;
    return SurfaceCoolingReadings{reference.surfaceTemperatureKelvin, patch, request.centerConvection,
        reference.volumeChangeCubicMetersPerSquareMeter, *ledge, *strip, planet};
}

} // namespace

std::optional<SurfaceCoolingReadings> sampleSurfaceCooling(SurfaceCoolingSession& session,
    SurfaceCoolingRequest request, std::stop_token stop, simulation::ParallelExecutor executor,
    engine::threading::NativeThreadPool* independentWorkers) {
    if (!std::isfinite(request.seconds) || request.seconds < 0.0 || stop.stop_requested()) return std::nullopt;
    if (request.seconds < session.latestRequestedSeconds) session = {};
    session.latestRequestedSeconds = request.seconds;
    const bool needsPlanet = request.includePlanetCooling &&
        (!session.planetReadings || session.planetReadingAgeSeconds != request.seconds ||
            session.planetReadings->origin.impactSeed != request.impactSeed ||
            !session.planet || session.planet->meltCoolingPlan != request.meltCoolingPlan);
    const bool conduction = request.centerConvection == MantleConvection::Disabled;
    const auto phaseLaw = request.includePlanetCooling ? PostImpactPhaseLaw::PressureDependent : PostImpactPhaseLaw::ShallowReference;
    std::optional<PostImpactPatchReadings> patch;
    std::optional<PostImpactPatchReadings> reference;

    const auto evaluateLocal = [&] {
        patch = samplePatch(conduction ? session.centerConduction : session.uniform, request.centerConvection,
            phaseLaw, request.seconds, stop, needsPlanet ? simulation::ParallelExecutor{} : executor);
    };
    const auto evaluateReference = [&] {
        reference = samplePatch(session.uniform, MantleConvection::Enabled, phaseLaw, request.seconds, stop);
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
                planetReady = samplePlanet(session, request, executor, stop);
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
        if (needsPlanet && patch && !stop.stop_requested()) planetReady = samplePlanet(session, request, executor, stop);
    }
    if (!patch || (conduction && !reference) || !planetReady || stop.stop_requested()) return std::nullopt;
    return measureSurfaceReadings(request, *patch, (conduction ? *reference : *patch).columns[postImpactPatchCenterIndex],
        request.includePlanetCooling ? session.planetReadings : std::nullopt);
}

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request);
}

} // namespace derivean::application
