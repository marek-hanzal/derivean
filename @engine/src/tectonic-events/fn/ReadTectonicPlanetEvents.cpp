#include "tectonic-events/fn/ReadTectonicPlanetEvents.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::engine::planetEvent {
namespace {

constexpr double minimumTectonicEventSeparationMeters = 1'400'000.0;
constexpr std::size_t maximumSelectedEventsPerCategory = 16U;

struct CandidateEdgeEvent {
    std::size_t edgeIndex = 0U;
    double primaryRank = 0.0;
    double secondaryRank = 0.0;
    glm::dvec3 surfaceDirection{1.0, 0.0, 0.0};
    double depthMeters = 0.0;
    double displacementMeters = 0.0;
    double surfaceVoxelStepMeters = 0.0;
    std::string_view title;
};

[[nodiscard]] bool isActivePlateBoundary(simulation::tectonicPlates::PlateBoundaryKind kind) noexcept {
    using enum simulation::tectonicPlates::PlateBoundaryKind;
    return kind == Divergent || kind == Convergent || kind == Transform;
}

[[nodiscard]] std::string_view tectonicEventTitle(
    simulation::tectonicPlates::PlateBoundaryKind kind,
    std::optional<simulation::crustEvolution::CrustBoundaryRole> crustRole) noexcept {
    if (crustRole) {
        using enum simulation::crustEvolution::CrustBoundaryRole;
        switch (*crustRole) {
        case DivergentRidge:
            return "Mid-ocean ridge";
        case ContinentalRift:
            return "Continental rift";
        case OceanicSubduction:
            return "Convergent subduction zone";
        case ContinentalCollision:
            return "Continental collision orogen";
        case TransformFault:
            return "Transform fault";
        case Interior:
        case StationarySuture:
            break;
        }
    }
    using enum simulation::tectonicPlates::PlateBoundaryKind;
    switch (kind) {
    case Divergent:
        return "Divergent rift";
    case Convergent:
        return "Convergent plate boundary";
    case Transform:
        return "Transform fault";
    case Interior:
    case Stationary:
        return "Lithosphere rupture";
    }
    return "Lithosphere rupture";
}

[[nodiscard]] std::vector<CandidateEdgeEvent> selectSeparatedPeaks(std::vector<CandidateEdgeEvent> candidates,
                                                                   double minimumSeparationCosine) {
    std::ranges::sort(candidates, [](const CandidateEdgeEvent& left, const CandidateEdgeEvent& right) {
        if (left.primaryRank != right.primaryRank) {
            return left.primaryRank > right.primaryRank;
        }
        if (left.secondaryRank != right.secondaryRank) {
            return left.secondaryRank > right.secondaryRank;
        }
        return left.edgeIndex < right.edgeIndex;
    });
    std::vector<CandidateEdgeEvent> selected;
    selected.reserve(std::min(candidates.size(), maximumSelectedEventsPerCategory));
    for (const CandidateEdgeEvent& candidate : candidates) {
        const bool tooClose = std::ranges::any_of(selected, [&](const CandidateEdgeEvent& accepted) {
            return glm::dot(candidate.surfaceDirection, accepted.surfaceDirection) > minimumSeparationCosine;
        });
        if (tooClose) {
            continue;
        }
        selected.push_back(candidate);
        if (selected.size() >= maximumSelectedEventsPerCategory) {
            break;
        }
    }
    return selected;
}

} // namespace

std::vector<PlanetEvent> readTectonicPlanetEvents(
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    const surfaceExplorer::PlanetarySurfaceRelief* relief) {
    std::vector<PlanetEvent> events;
    if (secularState.grid == nullptr || secularState.cells.size() != secularState.grid->totalCellCount) {
        return events;
    }
    const auto& grid = *secularState.grid;
    const auto& tectonicEdges = secularState.tectonicPlates.edges;
    const bool hasReliefColumns =
        relief != nullptr && surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief) && relief->grid.get() == &grid;
    const double planetRadiusMeters =
        grid.planetRadiusMeters > 0.0 ? grid.planetRadiusMeters : secularState.configuration.planetRadiusMeters;
    const double minimumSeparationCosine =
        std::cos(std::clamp(minimumTectonicEventSeparationMeters / planetRadiusMeters, 0.0, std::numbers::pi));

    std::vector<CandidateEdgeEvent> fractureCandidates;
    std::vector<CandidateEdgeEvent> reliefStepCandidates;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& gridEdge = grid.edges[edgeIndex];
        const glm::dvec3 midpoint{
            gridEdge.voronoiStartDirection.coordinateX + gridEdge.voronoiEndDirection.coordinateX,
            gridEdge.voronoiStartDirection.coordinateY + gridEdge.voronoiEndDirection.coordinateY,
            gridEdge.voronoiStartDirection.coordinateZ + gridEdge.voronoiEndDirection.coordinateZ,
        };
        const double midpointLength = glm::length(midpoint);
        if (midpointLength <= 0.0) {
            continue;
        }
        const glm::dvec3 surfaceDirection = midpoint / midpointLength;
        const double voxelStepMeters =
            hasReliefColumns ? (static_cast<double>(relief->cellColumns[gridEdge.secondCellIndex].topLayer) -
                                static_cast<double>(relief->cellColumns[gridEdge.firstCellIndex].topLayer)) *
                                   surfaceExplorer::surfaceVoxelHeightMeters
                             : 0.0;

        if (edgeIndex < tectonicEdges.size()) {
            const auto& edgeState = tectonicEdges[edgeIndex];
            const bool isBoundary = isActivePlateBoundary(edgeState.boundaryKind);
            const bool isRuptured = edgeState.damage >= simulation::tectonicPlates::lithosphereRuptureDamageThreshold;
            if (isBoundary || isRuptured) {
                const double relativeSpeedMetersPerSecond =
                    std::hypot(edgeState.normalConvergenceMetersPerSecond, edgeState.tangentialSlipMetersPerSecond);
                const double annualSlipMeters =
                    relativeSpeedMetersPerSecond * simulation::chronology::secondsPerJulianYear;
                const double meanLithosphereDepthMeters =
                    0.5 * (secularState.cells[gridEdge.firstCellIndex].thermalLithosphereThicknessMeters +
                           secularState.cells[gridEdge.secondCellIndex].thermalLithosphereThicknessMeters);
                const std::optional<simulation::crustEvolution::CrustBoundaryRole> crustRole =
                    edgeIndex < secularState.crust.edges.size()
                        ? std::optional{secularState.crust.edges[edgeIndex].boundaryRole}
                        : std::nullopt;
                fractureCandidates.push_back(CandidateEdgeEvent{
                    .edgeIndex = edgeIndex,
                    .primaryRank = annualSlipMeters,
                    .secondaryRank = edgeState.stressPascals,
                    .surfaceDirection = surfaceDirection,
                    .depthMeters = meanLithosphereDepthMeters,
                    .displacementMeters = annualSlipMeters,
                    .surfaceVoxelStepMeters = voxelStepMeters,
                    .title = tectonicEventTitle(edgeState.boundaryKind, crustRole),
                });
            }
        }
        if (std::abs(voxelStepMeters) > 0.0) {
            reliefStepCandidates.push_back(CandidateEdgeEvent{
                .edgeIndex = edgeIndex,
                .primaryRank = std::abs(voxelStepMeters),
                .secondaryRank = 0.0,
                .surfaceDirection = surfaceDirection,
                .depthMeters = 0.0,
                .displacementMeters = voxelStepMeters,
                .surfaceVoxelStepMeters = voxelStepMeters,
                .title = "Surface elevation step",
            });
        }
    }

    for (const CandidateEdgeEvent& peak :
         selectSeparatedPeaks(std::move(fractureCandidates), minimumSeparationCosine)) {
        // Leave occurredAtSeconds unset until tectonic edges track individual rupture onset timestamps;
        // planetary plateTectonicsOnsetAgeYears must not be backdated onto later-activating faults.
        events.push_back(PlanetEvent{
            .identifier = "tectonic-edge-" + std::to_string(peak.edgeIndex) + "-rupture",
            .kind = PlanetEventKind::CrustFracture,
            .title = peak.title,
            .surfaceDirection = peak.surfaceDirection,
            .occurredAtSeconds = std::nullopt,
            .depthMeters = peak.depthMeters,
            .displacementMeters = peak.displacementMeters,
            .surfaceVoxelStepMeters = peak.surfaceVoxelStepMeters,
        });
    }
    for (const CandidateEdgeEvent& peak :
         selectSeparatedPeaks(std::move(reliefStepCandidates), minimumSeparationCosine)) {
        events.push_back(PlanetEvent{
            .identifier = "surface-edge-" + std::to_string(peak.edgeIndex) + "-step",
            .kind = PlanetEventKind::TerrainMovement,
            .title = peak.title,
            .surfaceDirection = peak.surfaceDirection,
            .occurredAtSeconds = std::nullopt,
            .depthMeters = 0.0,
            .displacementMeters = peak.displacementMeters,
            .surfaceVoxelStepMeters = peak.surfaceVoxelStepMeters,
        });
    }
    return events;
}

} // namespace derivean::engine::planetEvent
