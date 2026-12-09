#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "shear-rim/fn/ReadShearRim.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <span>
#include <tuple>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool workCloses(const shearFracture::ShearWork& work) {
    const double input = work.drivingWorkJoules + work.confinementWorkJoules;
    const double output = work.elasticEnergyJoules + work.fractureWorkJoules +
        work.frictionHeatJoules + work.releasedMechanicalEnergyJoules;
    return std::abs(input - output) <= 1e-12 * std::max(1.0, std::abs(input));
}

[[nodiscard]] bool supportBalances(const shearFracture::CoupledShearReading& shear) {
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
    const double supportForce = shear.supportOffsetMeters * largestArea *
        silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin / postImpact::lidDeformationBankWidthMeters;
    return std::abs(supportForce - contactForce) <= 1e-12 * std::max(1.0, forceMagnitude);
}

} // namespace

int runPostImpactLidNeighborTests() {
    using namespace postImpact;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr double laterAge = 100000 * yearSeconds;
    auto releasedSession = buildPostImpactPlanetSession(true, 42U);
    auto heldSession = buildPostImpactPlanetSession(true, 42U);
    if (!releasedSession || !heldSession) return 1;
    heldSession->holdPrimaryLidContact = true;

    const auto later = evaluatePostImpactPlanetCooling(laterAge, true, 42U);
    if (!later || !later->lidDeformation) return 1;
    const auto& laterLid = *later->lidDeformation;
    const auto& primary = laterLid.shear.contacts.front();
    const auto& neighbor = laterLid.shear.contacts[1];
    const auto firstFailure = primary.bands.front().fractureAgeSeconds;
    if (!firstFailure) return 1;
    const auto before = samplePostImpactPlanetCooling(*releasedSession, std::nextafter(*firstFailure, 0.0));
    const auto released = samplePostImpactPlanetCooling(*releasedSession, *firstFailure);
    const auto held = samplePostImpactPlanetCooling(*heldSession, *firstFailure);
    if (!before || !before->lidDeformation || !released || !released->lidDeformation || !held || !held->lidDeformation) return 1;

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
    const std::array firstCorners{coordinates(firstEdge.voronoiStartDirection), coordinates(firstEdge.voronoiEndDirection)};
    const bool adjacent = laterLid.edgeIndices.front() != laterLid.edgeIndices[1] &&
        std::ranges::all_of(std::span(laterLid.edgeIndices).first(laterLid.contactCount), sharesBank) &&
        (std::ranges::find(firstCorners, coordinates(secondEdge.voronoiStartDirection)) != firstCorners.end() ||
            std::ranges::find(firstCorners, coordinates(secondEdge.voronoiEndDirection)) != firstCorners.end());
    const bool identicalCooling = released->surfaceTemperaturesKelvin == held->surfaceTemperaturesKelvin &&
        released->solidLidVolumeChangeCubicMeters == held->solidLidVolumeChangeCubicMeters &&
        released->radiatedEnergyJoules == held->radiatedEnergyJoules &&
        releasedNeighbor.loading == heldNeighbor.loading;
    const auto& releasedBand = releasedNeighbor.bands.front();
    const auto& heldBand = heldNeighbor.bands.front();
    const bool transfer = !before->lidDeformation->shear.contacts.front().bands.front().fractureAgeSeconds &&
        !heldLid.shear.contacts.front().bands.front().fractureAgeSeconds &&
        releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals > 0.0 &&
        releasedBand.stressBeforeFracturePascals > heldBand.stressBeforeFracturePascals &&
        releasedBand.availableFractureWorkJoules > heldBand.availableFractureWorkJoules &&
        std::abs(releasedBand.stressBeforeFracturePascals) > releasedNeighbor.loading.frictionLimitsPascals.front();
    const auto verifiesFracture = [](const auto& contact) {
        for (std::size_t bandIndex = 0; bandIndex < contact.bands.size(); ++bandIndex) {
            const auto& band = contact.bands[bandIndex];
            if (!band.fractureAgeSeconds) continue;
            if (!(std::abs(band.stressBeforeFracturePascals) > 0.0 &&
                band.availableFractureWorkJoules >= band.requiredFractureWorkJoules &&
                band.requiredFractureWorkJoules > 0.0)) return false;
        }
        return true;
    };
    const bool fracture = std::ranges::all_of(laterLid.shear.contacts, verifiesFracture);
    const auto beforeRim = shearFracture::readShearRim(before->lidDeformation->shear);
    const auto releasedRim = shearFracture::readShearRim(releasedLid.shear);
    const auto rim = shearFracture::readShearRim(laterLid.shear);
    const bool closedAndMoved = beforeRim.throughCutContactCount == 2 && !beforeRim.throughCutAgeSeconds &&
        releasedRim.throughCutAgeSeconds == firstFailure && rim.throughCutAgeSeconds == firstFailure &&
        rim.throughCutContactCount == laterLid.contactCount &&
        laterLid.shear.supportOffsetMeters > releasedLid.shear.supportOffsetMeters &&
        neighbor.bands.front().slipMeters > releasedBand.slipMeters;
    const bool history = neighbor.bands.front().fractureAgeSeconds == releasedBand.fractureAgeSeconds &&
        releasedLid.fractureDepthMeters == laterLid.fractureDepthMeters &&
        releasedLid.shear.work.fractureWorkJoules == laterLid.shear.work.fractureWorkJoules;
    const auto& grid = postImpactPlanetGrid();
    const auto expectedEdges = std::span(grid.cellIncidentEdgeIndices[laterLid.sharedRegionIndex]).first(
        grid.cellPolygonVertexCounts[laterLid.sharedRegionIndex]);
    const bool completePerimeter = rim.contactCount == expectedEdges.size() &&
        std::ranges::is_permutation(std::span(laterLid.edgeIndices).first(laterLid.contactCount), expectedEdges);
    const auto heldLater = samplePostImpactPlanetCooling(*heldSession, laterAge);
    if (!heldLater || !heldLater->lidDeformation) return 1;
    const auto heldRim = shearFracture::readShearRim(heldLater->lidDeformation->shear);
    const bool controlRemainsJoined = !heldRim.throughCutAgeSeconds &&
        heldRim.throughCutContactCount == heldRim.contactCount - 1 &&
        std::ranges::equal(heldLater->surfaceContraction, later->surfaceContraction, [](const auto& first, const auto& second) {
            return first.solidDepthMeters == second.solidDepthMeters &&
                first.volumeChangeCubicMetersPerSquareMeter == second.volumeChangeCubicMetersPerSquareMeter;
        }) && heldLater->solidLidVolumeChangeCubicMeters == later->solidLidVolumeChangeCubicMeters;
    std::printf("[post-impact-lid-rim] edges=%zu through-cut=%zu cut age=%.9g yr support=%+.9g m (first fracture support=%+.9g m)\n",
        rim.contactCount, rim.throughCutContactCount, rim.throughCutAgeSeconds.value_or(0.0) / yearSeconds,
        laterLid.shear.supportOffsetMeters, releasedLid.shear.supportOffsetMeters);
    for (std::size_t index = 0; index < laterLid.contactCount; ++index) {
        const auto& contact = laterLid.shear.contacts[index];
        std::printf("[post-impact-lid-rim] edge %zu: depth=%.9g m, shallow %.9g yr, deep %.9g yr, slip=%+.9g m\n",
            laterLid.edgeIndices[index], contact.loading.sharedSolidDepthMeters,
            contact.bands.front().fractureAgeSeconds.value_or(0.0) / yearSeconds,
            contact.bands.back().fractureAgeSeconds.value_or(0.0) / yearSeconds, contact.bands.front().slipMeters);
    }
    const auto replay = samplePostImpactPlanetCooling(*releasedSession, laterAge);
    const bool replayMatches = replay && replay->lidDeformation == later->lidDeformation;
    const double thermalResidual = (later->storedEnergyLossJoules + later->absorbedEnergyJoules -
        later->radiatedEnergyJoules) / later->radiatedEnergyJoules;
    const bool balanced = workCloses(releasedLid.shear.work) && workCloses(heldLid.shear.work) &&
        workCloses(laterLid.shear.work) && workCloses(heldLater->lidDeformation->shear.work) &&
        supportBalances(releasedLid.shear) && supportBalances(laterLid.shear) &&
        std::abs(thermalResidual) < 1e-10;
    std::printf("[post-impact-lid-neighbor] edges %zu and %zu, shared region %zu, primary %.6f yr, neighbor shallow %.6f yr, deep %.6f yr\n",
        laterLid.edgeIndices.front(), laterLid.edgeIndices[1], laterLid.sharedRegionIndex,
        *firstFailure / yearSeconds, neighbor.bands.front().fractureAgeSeconds.value_or(0.0) / yearSeconds,
        neighbor.bands.back().fractureAgeSeconds.value_or(0.0) / yearSeconds);
    std::printf("[post-impact-lid-neighbor] first event transfer %+.9g Pa, neighbor stress before own fracture %.9g Pa held versus %.9g Pa released; neighbor slip at 100 kyr %+.9g m\n",
        releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals,
        heldBand.stressBeforeFracturePascals, releasedBand.stressBeforeFracturePascals, neighbor.bands.front().slipMeters);
    std::printf("[post-impact-lid-neighbor] available work %.9g J held versus %.9g J released, threshold %.9g J\n",
        heldBand.availableFractureWorkJoules, releasedBand.availableFractureWorkJoules,
        releasedBand.requiredFractureWorkJoules);
    std::printf("[post-impact-lid-neighbor] adjacency=%d perimeter=%d closed and moved=%d held=%d cooling=%d transfer=%d fracture=%d history=%d replay=%d balance=%d\n",
        adjacent, completePerimeter, closedAndMoved, controlRemainsJoined, identicalCooling, transfer, fracture, history, replayMatches, balanced);
    return adjacent && completePerimeter && closedAndMoved && controlRemainsJoined && identicalCooling && transfer && fracture &&
        history && replayMatches && balanced ? 0 : 1;
}

} // namespace derivean::simulation::test
