#include "SharedPostImpactSessionFixture.hpp"
#include "TestParallelExecutor.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "shear-rim/fn/ReadShearRim.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <span>
#include <tuple>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool workCloses(const shearFracture::ShearWork& work) {
    const double input = work.drivingWorkJoules + work.confinementWorkJoules;
    const double output = work.elasticEnergyJoules + work.gravitationalEnergyJoules + work.fractureWorkJoules +
                          work.frictionHeatJoules + work.releasedMechanicalEnergyJoules;
    return std::abs(input - output) <= 1e-12 * std::max(1.0, std::abs(input));
}

[[nodiscard]] bool supportBalances(const postImpact::PostImpactLidDeformation& lid) {
    const auto& shear = lid.shear;
    double largestArea = 0.0;
    double contactForce = 0.0;
    double forceMagnitude = 0.0;
    for (const auto& contact : shear.contacts) {
        const auto& load = contact.loading;
        const double area = load.sharedSolidDepthMeters * load.strikeLengthMeters;
        largestArea = std::max(largestArea, area);
        const double force = area * (contact.bands.front().stressPascals + contact.bands.back().stressPascals) / 2.0;
        contactForce += load.directionFromSharedBank * force;
        forceMagnitude += std::abs(force);
    }
    const double centralArea = postImpact::postImpactPlanetGrid().cellAreasSquareMeters[lid.sharedRegionIndex];
    const double equivalentArea = 1.0 / (1.0 / centralArea + 1.0 / lid.surroundingAreaSquareMeters);
    const double gravityStiffness = postImpact::mantleDensityKilogramsPerCubicMeter *
                                    postImpact::surfaceGravityMetersPerSecondSquared * equivalentArea;
    const double supportForce =
        shear.supportOffsetMeters *
        (gravityStiffness + largestArea * silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin /
                                postImpact::lidDeformationBankWidthMeters);
    const double expectedGravitationalEnergy =
        0.5 * gravityStiffness * shear.supportOffsetMeters * shear.supportOffsetMeters;
    if (std::abs(shear.work.gravitationalEnergyJoules - expectedGravitationalEnergy) >
        1e-12 * std::max(1.0, expectedGravitationalEnergy)) {
        return false;
    }
    return std::abs(supportForce - contactForce) <= 1e-12 * std::max(1.0, forceMagnitude);
}

} // namespace

int verifyPostImpactLidNeighbor(postImpact::PostImpactPhaseLaw phaseLaw) {
    using namespace postImpact;
    constexpr double yearSeconds = 365.25 * 86400.0;
    const double laterAge = (phaseLaw == PostImpactPhaseLaw::PressureDependent ? 1000.0 : 100000.0) * yearSeconds;
    const auto executor = makeTestParallelExecutor();
    std::optional<PostImpactPlanetSession> releasedSession;
    std::optional<PostImpactPlanetCooling> later;
    if (phaseLaw == PostImpactPhaseLaw::PressureDependent) {
        releasedSession = sharedDefaultSeedSessionAt700Years();
        if (const auto& checkpoint = sharedDefaultSeedCheckpointAt1000Years()) {
            later = checkpoint->cooling;
        }
    } else {
        releasedSession = buildPostImpactPlanetSession(true, 42U, phaseLaw);
        auto directSession = buildPostImpactPlanetSession(true, 42U, phaseLaw);
        if (!directSession) {
            return 1;
        }
        later = samplePostImpactPlanetCooling(*directSession, laterAge, executor);
    }
    if (!releasedSession || !later || !later->lidDeformation) {
        return 1;
    }
    const auto& laterLid = *later->lidDeformation;
    const auto& primary = laterLid.shear.contacts.front();
    const auto& neighbor = laterLid.shear.contacts[1];
    const auto firstFailure = primary.bands.front().fractureAgeSeconds;
    if (!firstFailure) {
        return 1;
    }
    const auto before = samplePostImpactPlanetCooling(*releasedSession, std::nextafter(*firstFailure, 0.0), executor);
    auto heldSession = *releasedSession;
    heldSession.holdPrimaryLidContact = true;
    const auto released = samplePostImpactPlanetCooling(*releasedSession, *firstFailure, executor);
    const auto held = samplePostImpactPlanetCooling(heldSession, *firstFailure, executor);
    if (!before || !before->lidDeformation || !released || !released->lidDeformation || !held ||
        !held->lidDeformation) {
        return 1;
    }

    const auto& releasedLid = *released->lidDeformation;
    const auto& heldLid = *held->lidDeformation;
    const auto& releasedNeighbor = releasedLid.shear.contacts[1];
    const auto& heldNeighbor = heldLid.shear.contacts[1];
    const auto& edges = postImpactPlanetGrid().edges;
    const auto sharesBank = [&](std::size_t edgeIndex) {
        const auto& edge = edges[edgeIndex];
        return edge.firstCellIndex == laterLid.sharedRegionIndex || edge.secondCellIndex == laterLid.sharedRegionIndex;
    };
    const auto& firstEdge = edges[laterLid.edgeIndices.front()];
    const auto& secondEdge = edges[laterLid.edgeIndices[1]];
    const auto coordinates = [](const auto& direction) {
        return std::tie(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
    };
    const std::array firstCorners{coordinates(firstEdge.voronoiStartDirection),
                                  coordinates(firstEdge.voronoiEndDirection)};
    const bool adjacent =
        laterLid.edgeIndices.front() != laterLid.edgeIndices[1] &&
        std::ranges::all_of(std::span(laterLid.edgeIndices).first(laterLid.contactCount), sharesBank) &&
        (std::ranges::find(firstCorners, coordinates(secondEdge.voronoiStartDirection)) != firstCorners.end() ||
         std::ranges::find(firstCorners, coordinates(secondEdge.voronoiEndDirection)) != firstCorners.end());
    const bool identicalCooling = released->surfaceTemperaturesKelvin == held->surfaceTemperaturesKelvin &&
                                  released->solidLidVolumeChangeCubicMeters == held->solidLidVolumeChangeCubicMeters &&
                                  released->radiatedEnergyJoules == held->radiatedEnergyJoules &&
                                  releasedNeighbor.loading == heldNeighbor.loading;
    const auto& releasedBand = releasedNeighbor.bands.front();
    const auto& heldBand = heldNeighbor.bands.front();
    const bool primaryRelease = !before->lidDeformation->shear.contacts.front().bands.front().fractureAgeSeconds &&
                                !heldLid.shear.contacts.front().bands.front().fractureAgeSeconds;
    const bool neighborResponse =
        phaseLaw == PostImpactPhaseLaw::PressureDependent
            ? releasedBand.fractureAgeSeconds && *releasedBand.fractureAgeSeconds < *firstFailure &&
                  releasedBand.fractureAgeSeconds == heldBand.fractureAgeSeconds &&
                  releasedBand.stressBeforeFracturePascals == heldBand.stressBeforeFracturePascals &&
                  releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals == 0.0
            : releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals > 0.0 &&
                  releasedBand.stressBeforeFracturePascals > heldBand.stressBeforeFracturePascals &&
                  releasedBand.availableFractureWorkJoules > heldBand.availableFractureWorkJoules &&
                  std::abs(releasedBand.stressBeforeFracturePascals) >
                      releasedNeighbor.loading.frictionLimitsPascals.front();
    const bool transfer = primaryRelease && neighborResponse;
    const auto verifiesFracture = [](const auto& contact) {
        for (std::size_t bandIndex = 0; bandIndex < contact.bands.size(); ++bandIndex) {
            const auto& band = contact.bands[bandIndex];
            if (!band.fractureAgeSeconds) {
                continue;
            }
            if (!(std::abs(band.stressBeforeFracturePascals) > 0.0 &&
                  band.availableFractureWorkJoules >= band.requiredFractureWorkJoules &&
                  band.requiredFractureWorkJoules > 0.0)) {
                return false;
            }
        }
        return true;
    };
    const bool fracture = std::ranges::all_of(laterLid.shear.contacts, verifiesFracture);
    const auto rim = shearFracture::readShearRim(laterLid.shear);
    if (!rim.throughCutAgeSeconds || *rim.throughCutAgeSeconds <= *firstFailure) {
        return 1;
    }
    const auto beforeClosure =
        samplePostImpactPlanetCooling(*releasedSession, std::nextafter(*rim.throughCutAgeSeconds, 0.0), executor);
    const auto closure = samplePostImpactPlanetCooling(*releasedSession, *rim.throughCutAgeSeconds, executor);
    if (!beforeClosure || !beforeClosure->lidDeformation || !closure || !closure->lidDeformation) {
        return 1;
    }
    const auto beforeRim = shearFracture::readShearRim(beforeClosure->lidDeformation->shear);
    const auto closedRim = shearFracture::readShearRim(closure->lidDeformation->shear);
    const bool closedAndMoved =
        beforeRim.throughCutContactCount < beforeRim.contactCount && !beforeRim.throughCutAgeSeconds &&
        closedRim.throughCutAgeSeconds == rim.throughCutAgeSeconds &&
        rim.throughCutContactCount == laterLid.contactCount &&
        laterLid.shear.supportOffsetMeters > closure->lidDeformation->shear.supportOffsetMeters &&
        neighbor.bands.front().slipMeters > releasedBand.slipMeters;
    const bool history =
        neighbor.bands.front().fractureAgeSeconds == releasedBand.fractureAgeSeconds &&
        closure->lidDeformation->fractureDepthMeters == laterLid.fractureDepthMeters &&
        closure->lidDeformation->shear.work.fractureWorkJoules == laterLid.shear.work.fractureWorkJoules;
    const auto& grid = postImpactPlanetGrid();
    const auto expectedEdges = std::span(grid.cellIncidentEdgeIndices[laterLid.sharedRegionIndex])
                                   .first(grid.cellPolygonVertexCounts[laterLid.sharedRegionIndex]);
    const bool completePerimeter =
        rim.contactCount == expectedEdges.size() &&
        std::ranges::is_permutation(std::span(laterLid.edgeIndices).first(laterLid.contactCount), expectedEdges);
    const auto heldLater = samplePostImpactPlanetCooling(heldSession, laterAge, executor);
    if (!heldLater || !heldLater->lidDeformation) {
        return 1;
    }
    const auto heldRim = shearFracture::readShearRim(heldLater->lidDeformation->shear);
    const bool controlRemainsJoined =
        !heldRim.throughCutAgeSeconds && heldRim.throughCutContactCount == heldRim.contactCount - 1 &&
        std::ranges::equal(heldLater->surfaceContraction, later->surfaceContraction,
                           [](const auto& first, const auto& second) {
                               return first.solidDepthMeters == second.solidDepthMeters &&
                                      first.volumeChangeCubicMetersPerSquareMeter ==
                                          second.volumeChangeCubicMetersPerSquareMeter;
                           }) &&
        heldLater->solidLidVolumeChangeCubicMeters == later->solidLidVolumeChangeCubicMeters;
    std::printf("[post-impact-lid-rim] edges=%zu through-cut=%zu cut age=%.9g yr support=%+.9g m (support at "
                "closure=%+.9g m)\n",
                rim.contactCount, rim.throughCutContactCount, rim.throughCutAgeSeconds.value_or(0.0) / yearSeconds,
                laterLid.shear.supportOffsetMeters, closure->lidDeformation->shear.supportOffsetMeters);
    for (std::size_t index = 0; index < laterLid.contactCount; ++index) {
        const auto& contact = laterLid.shear.contacts[index];
        std::printf("[post-impact-lid-rim] edge %zu: depth=%.9g m, shallow %.9g yr, deep %.9g yr, slip=%+.9g m\n",
                    laterLid.edgeIndices[index], contact.loading.sharedSolidDepthMeters,
                    contact.bands.front().fractureAgeSeconds.value_or(0.0) / yearSeconds,
                    contact.bands.back().fractureAgeSeconds.value_or(0.0) / yearSeconds,
                    contact.bands.front().slipMeters);
    }
    if (!later->lidTransport || !closure->lidTransport) {
        return 1;
    }
    const auto& movements = later->lidTransport->substrateVolumeChangeCubicMetersPerSquareMeter;
    const double centralMotion = movements[laterLid.sharedRegionIndex];
    double transferredInCubicMeters = 0.0;
    double transferredOutCubicMeters = 0.0;
    std::size_t changedRegions = 0;
    for (std::size_t region = 0; region < movements.size(); ++region) {
        const double volume = movements[region] * grid.cellAreasSquareMeters[region];
        if (volume == 0.0) {
            continue;
        }
        ++changedRegions;
        transferredInCubicMeters += std::max(0.0, volume);
        transferredOutCubicMeters += std::min(0.0, volume);
    }
    const bool transport =
        !beforeClosure->lidTransport && !heldLater->lidTransport && centralMotion > 0.0 &&
        changedRegions == expectedEdges.size() + 1 &&
        std::abs(transferredInCubicMeters + transferredOutCubicMeters) <= 1e-12 * transferredInCubicMeters;
    std::printf("[post-impact-lid-transport] central %+.9g m3/m2, volume %+.9g m3 in / %+.9g m3 out, gravitational "
                "energy %.9g J\n",
                centralMotion, transferredInCubicMeters, transferredOutCubicMeters,
                laterLid.shear.work.gravitationalEnergyJoules);
    const auto replay = samplePostImpactPlanetCooling(*releasedSession, laterAge, executor);
    const bool replayMatches =
        replay && replay->lidDeformation == later->lidDeformation && replay->lidTransport == later->lidTransport;
    const double thermalResidual =
        (later->storedEnergyLossJoules + later->absorbedEnergyJoules - later->radiatedEnergyJoules) /
        later->radiatedEnergyJoules;
    const bool balanced = workCloses(releasedLid.shear.work) && workCloses(heldLid.shear.work) &&
                          workCloses(laterLid.shear.work) && workCloses(heldLater->lidDeformation->shear.work) &&
                          supportBalances(releasedLid) && supportBalances(laterLid) &&
                          std::abs(thermalResidual) < 1e-10;
    std::printf("[post-impact-lid-neighbor] edges %zu and %zu, shared region %zu, primary %.6f yr, neighbor shallow "
                "%.6f yr, deep %.6f yr\n",
                laterLid.edgeIndices.front(), laterLid.edgeIndices[1], laterLid.sharedRegionIndex,
                *firstFailure / yearSeconds, neighbor.bands.front().fractureAgeSeconds.value_or(0.0) / yearSeconds,
                neighbor.bands.back().fractureAgeSeconds.value_or(0.0) / yearSeconds);
    std::printf("[post-impact-lid-neighbor] first event transfer %+.9g Pa, neighbor stress before own fracture %.9g Pa "
                "held versus %.9g Pa released; neighbor slip at %.0f kyr %+.9g m\n",
                releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals,
                heldBand.stressBeforeFracturePascals, releasedBand.stressBeforeFracturePascals,
                laterAge / (1000.0 * yearSeconds), neighbor.bands.front().slipMeters);
    std::printf("[post-impact-lid-neighbor] available work %.9g J held versus %.9g J released, threshold %.9g J\n",
                heldBand.availableFractureWorkJoules, releasedBand.availableFractureWorkJoules,
                releasedBand.requiredFractureWorkJoules);
    std::printf("[post-impact-lid-neighbor] adjacency=%d perimeter=%d closed and moved=%d held=%d cooling=%d "
                "transfer=%d fracture=%d history=%d replay=%d balance=%d transport=%d\n",
                adjacent, completePerimeter, closedAndMoved, controlRemainsJoined, identicalCooling, transfer, fracture,
                history, replayMatches, balanced, transport);
    return adjacent && completePerimeter && closedAndMoved && controlRemainsJoined && identicalCooling && transfer &&
                   fracture && history && replayMatches && balanced && transport
               ? 0
               : 1;
}

int runPostImpactLidNeighborTests() {
    return verifyPostImpactLidNeighbor(postImpact::PostImpactPhaseLaw::ShallowReference) +
           verifyPostImpactLidNeighbor(postImpact::PostImpactPhaseLaw::PressureDependent);
}

} // namespace derivean::simulation::test
