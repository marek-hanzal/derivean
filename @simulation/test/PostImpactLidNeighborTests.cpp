#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <tuple>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool workCloses(const shearFracture::ShearWork& work) {
    const double input = work.drivingWorkJoulesPerMeter + work.confinementWorkJoulesPerMeter;
    const double output = work.elasticEnergyJoulesPerMeter + work.fractureWorkJoulesPerMeter +
        work.frictionHeatJoulesPerMeter + work.releasedMechanicalEnergyJoulesPerMeter;
    return std::abs(input - output) <= 1e-12 * std::max(1.0, std::abs(input));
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
    const auto& neighbor = laterLid.shear.contacts.back();
    const auto firstFailure = primary.bands.front().fractureAgeSeconds;
    if (!firstFailure) return 1;
    const auto before = samplePostImpactPlanetCooling(*releasedSession, std::nextafter(*firstFailure, 0.0));
    const auto released = samplePostImpactPlanetCooling(*releasedSession, *firstFailure);
    const auto held = samplePostImpactPlanetCooling(*heldSession, *firstFailure);
    if (!before || !before->lidDeformation || !released || !released->lidDeformation || !held || !held->lidDeformation) return 1;

    const auto& releasedLid = *released->lidDeformation;
    const auto& heldLid = *held->lidDeformation;
    const auto& releasedNeighbor = releasedLid.shear.contacts.back();
    const auto& heldNeighbor = heldLid.shear.contacts.back();
    const auto& edges = postImpactPlanetGrid().edges;
    const auto sharesBank = [&](std::size_t edgeIndex) {
        const auto& edge = edges[edgeIndex];
        return edge.firstCellIndex == laterLid.sharedRegionIndex || edge.secondCellIndex == laterLid.sharedRegionIndex;
    };
    const auto& firstEdge = edges[laterLid.edgeIndices.front()];
    const auto& secondEdge = edges[laterLid.edgeIndices.back()];
    const auto coordinates = [](const auto& direction) {
        return std::tie(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
    };
    const std::array firstCorners{coordinates(firstEdge.voronoiStartDirection), coordinates(firstEdge.voronoiEndDirection)};
    const bool adjacent = laterLid.edgeIndices.front() != laterLid.edgeIndices.back() &&
        std::ranges::all_of(laterLid.edgeIndices, sharesBank) &&
        (std::ranges::find(firstCorners, coordinates(secondEdge.voronoiStartDirection)) != firstCorners.end() ||
            std::ranges::find(firstCorners, coordinates(secondEdge.voronoiEndDirection)) != firstCorners.end());
    const bool identicalCooling = released->surfaceTemperaturesKelvin == held->surfaceTemperaturesKelvin &&
        released->solidLidVolumeChangeCubicMeters == held->solidLidVolumeChangeCubicMeters &&
        released->radiatedEnergyJoules == held->radiatedEnergyJoules &&
        releasedNeighbor.loading == heldNeighbor.loading;
    const auto& partiallySampledNeighbor = before->lidDeformation->shear.contacts.back().bands.front();
    const auto& releasedBand = releasedNeighbor.bands.front();
    const auto& heldBand = heldNeighbor.bands.front();
    const bool transfer = !before->lidDeformation->shear.contacts.front().bands.front().fractureAgeSeconds &&
        !partiallySampledNeighbor.fractureAgeSeconds && !heldLid.shear.contacts.front().bands.front().fractureAgeSeconds &&
        releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals > 0.0 &&
        releasedBand.stressBeforeFracturePascals > heldBand.stressBeforeFracturePascals &&
        releasedBand.availableFractureWorkJoulesPerMeter > heldBand.availableFractureWorkJoulesPerMeter;
    const bool fracture = releasedBand.fractureAgeSeconds == firstFailure && heldBand.fractureAgeSeconds == firstFailure &&
        releasedBand.stressBeforeFracturePascals > releasedNeighbor.loading.frictionLimitsPascals.front() &&
        heldBand.stressBeforeFracturePascals > heldNeighbor.loading.frictionLimitsPascals.front() &&
        releasedBand.availableFractureWorkJoulesPerMeter >= releasedBand.requiredFractureWorkJoulesPerMeter &&
        heldBand.availableFractureWorkJoulesPerMeter >= heldBand.requiredFractureWorkJoulesPerMeter &&
        heldBand.requiredFractureWorkJoulesPerMeter == releasedBand.requiredFractureWorkJoulesPerMeter &&
        heldBand.requiredFractureWorkJoulesPerMeter > 0.0;
    const bool history = neighbor.bands.front().fractureAgeSeconds == releasedBand.fractureAgeSeconds &&
        neighbor.bands.front().stressBeforeFracturePascals == releasedBand.stressBeforeFracturePascals &&
        neighbor.bands.front().slipMeters > releasedBand.slipMeters &&
        laterLid.fractureDepthMeters == releasedLid.fractureDepthMeters &&
        laterLid.shear.work.fractureWorkJoulesPerMeter == releasedLid.shear.work.fractureWorkJoulesPerMeter;
    const auto replay = samplePostImpactPlanetCooling(*releasedSession, laterAge);
    const bool replayMatches = replay && replay->lidDeformation == later->lidDeformation;
    const double thermalResidual = (later->storedEnergyLossJoules + later->absorbedEnergyJoules -
        later->radiatedEnergyJoules) / later->radiatedEnergyJoules;
    const bool balanced = workCloses(releasedLid.shear.work) && workCloses(heldLid.shear.work) &&
        workCloses(laterLid.shear.work) && std::abs(thermalResidual) < 1e-10;
    std::printf("[post-impact-lid-neighbor] edges %zu and %zu, shared region %zu, primary %.6f yr, neighbor shallow %.6f yr, deep %.6f yr\n",
        laterLid.edgeIndices.front(), laterLid.edgeIndices.back(), laterLid.sharedRegionIndex,
        *firstFailure / yearSeconds, neighbor.bands.front().fractureAgeSeconds.value_or(0.0) / yearSeconds,
        neighbor.bands.back().fractureAgeSeconds.value_or(0.0) / yearSeconds);
    std::printf("[post-impact-lid-neighbor] first event transfer %+.9g Pa, neighbor stress before own fracture %.9g Pa held versus %.9g Pa released; neighbor slip at 100 kyr %+.9g m\n",
        releasedLid.shear.neighborShallowStressChangeAtPrimaryFracturePascals,
        heldBand.stressBeforeFracturePascals, releasedBand.stressBeforeFracturePascals, neighbor.bands.front().slipMeters);
    std::printf("[post-impact-lid-neighbor] available work %.9g J/m held versus %.9g J/m released, threshold %.9g J/m\n",
        heldBand.availableFractureWorkJoulesPerMeter, releasedBand.availableFractureWorkJoulesPerMeter,
        releasedBand.requiredFractureWorkJoulesPerMeter);
    std::printf("[post-impact-lid-neighbor] adjacency=%d cooling=%d transfer=%d fracture=%d history=%d replay=%d balance=%d\n",
        adjacent, identicalCooling, transfer, fracture, history, replayMatches, balanced);
    return adjacent && identicalCooling && transfer && fracture && history && replayMatches && balanced ? 0 : 1;
}

} // namespace derivean::simulation::test
