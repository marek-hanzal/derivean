// Cohesion note (297 lines): single-responsibility deterministic 10-stop planetary coordinate and monotonic solar
// schedule resolver (Pole, Equator, 5km Summit, Canyon, Coastline, Underwater, Night, Desert, Glacier, Basalt Cliffs).
#include "planet-tour-verifier/fn/ResolvePlanetTourStops.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/fn/ResolveCoastlineTourStop.hpp"
#include "planet-tour-verifier/fn/TourStopGeometryHelpers.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

namespace derivean::application::planetTour {
namespace {

[[nodiscard]] glm::dvec3 refineLocalHighestSummitDirection(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                           double radiusMeters,
                                                           const glm::dvec3& seedDirection) noexcept {
    const auto baseGeographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({seedDirection.x, seedDirection.y, seedDirection.z});
    glm::dvec3 bestDirection = glm::normalize(seedDirection);
    double bestElevationMeters = detail::measureSurfaceSite(relief, radiusMeters, bestDirection).groundElevationMeters;

    constexpr int halfGridSteps = 3;
    constexpr double angularStepDegrees = 0.12;
    for (int deltaLatitudeIndex = -halfGridSteps; deltaLatitudeIndex <= halfGridSteps; ++deltaLatitudeIndex) {
        for (int deltaLongitudeIndex = -halfGridSteps; deltaLongitudeIndex <= halfGridSteps; ++deltaLongitudeIndex) {
            const double candidateLatitude = std::clamp(
                baseGeographic.latitudeDegrees + static_cast<double>(deltaLatitudeIndex) * angularStepDegrees, -89.0,
                89.0);
            const double candidateLongitude =
                baseGeographic.longitudeDegrees + static_cast<double>(deltaLongitudeIndex) * angularStepDegrees;
            const glm::dvec3 candidateDirection = detail::toGlmDirection(
                simulation::sphere::computeDirectionFromGeographicDegrees(candidateLatitude, candidateLongitude));
            const double candidateElevation =
                detail::measureSurfaceSite(relief, radiusMeters, candidateDirection).groundElevationMeters;
            if (candidateElevation > bestElevationMeters) {
                bestElevationMeters = candidateElevation;
                bestDirection = candidateDirection;
            }
        }
    }
    return bestDirection;
}

[[nodiscard]] std::optional<glm::dvec3> findTopArchetypePinDirection(
    const engine::terrainArchetypes::PlanetArchetypeCatalog& catalog,
    engine::terrainArchetypes::ArchetypeIdentifier targetArchetype) noexcept {
    for (const auto& pin : catalog.pins) {
        if (pin.identifier == targetArchetype) {
            return detail::toGlmDirection(pin.unitDirection);
        }
    }
    return std::nullopt;
}

} // namespace

std::expected<std::vector<ResolvedTourStopPose>, std::string> resolvePlanetTourStops(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::SurfaceRelief& relief,
    std::uint64_t astronomySeed) {
    const auto* const columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U || relief.planetaryCells == nullptr ||
        !relief.planetaryCells->grid) {
        return std::unexpected("Planet snapshot or planetary surface relief is incomplete.");
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto& planetary = *relief.planetaryCells;
    const auto& waterDepths = planetary.hydrosphere.cellWaterDepthMeters;
    const auto& surfaceIce = planetary.hydrosphere.cellSurfaceIceFraction;

    const auto archetypeCatalog = engine::terrainArchetypes::buildPlanetArchetypeCatalog(*columns, {}, {}, nullptr);

    const auto isDryColumn = [&](std::uint32_t columnIndex) noexcept {
        return columnIndex >= waterDepths.size() || waterDepths[columnIndex] <= 0.0f;
    };
    const auto directionOfColumn = [&](std::uint32_t columnIndex) noexcept {
        return detail::toGlmDirection(grid.cellDirections[columnIndex]);
    };
    const auto selectHighestScoringColumn = [&](auto&& scoreFunction) -> std::optional<std::uint32_t> {
        double bestScore = -std::numeric_limits<double>::infinity();
        std::optional<std::uint32_t> selectedIndex{};
        for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
            const double score = scoreFunction(columnIndex);
            if (std::isfinite(score) && score > bestScore) {
                bestScore = score;
                selectedIndex = columnIndex;
            }
        }
        return selectedIndex;
    };

    // 01. North Pole: prefer dry/icy polar landmass if present; otherwise stress-test spin-axis tangent frame
    // at 88.75N.
    const auto polarLandColumn = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[columnIndex]);
        if (geographic.latitudeDegrees < 82.0 || !isDryColumn(columnIndex)) {
            return -std::numeric_limits<double>::infinity();
        }
        const double iceBonus =
            columnIndex < surfaceIce.size() ? static_cast<double>(surfaceIce[columnIndex]) * 5.0 : 0.0;
        return geographic.latitudeDegrees + iceBonus;
    });
    const glm::dvec3 poleDirection =
        polarLandColumn.has_value()
            ? directionOfColumn(*polarLandColumn)
            : detail::toGlmDirection(simulation::sphere::computeDirectionFromGeographicDegrees(88.75, 0.0));

    // 02. Equator: highest-relief dry land within +-4 deg of the geographic equator.
    const auto equatorColumn = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[columnIndex]);
        if (std::abs(geographic.latitudeDegrees) > 4.0 || !isDryColumn(columnIndex)) {
            return -std::numeric_limits<double>::infinity();
        }
        return 1000.0 - std::abs(geographic.latitudeDegrees) * 50.0 + columns->elevationMeters[columnIndex] * 0.1;
    });
    const glm::dvec3 equatorDirection =
        equatorColumn.has_value()
            ? directionOfColumn(*equatorColumn)
            : detail::toGlmDirection(simulation::sphere::computeDirectionFromGeographicDegrees(0.0, 0.0));

    // 03. 5km Summit: find highest alpine peak (~5 km) for high-altitude massif framing and ridge grounding.
    const auto highestPeakColumn = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        return isDryColumn(columnIndex) ? columns->elevationMeters[columnIndex]
                                        : -std::numeric_limits<double>::infinity();
    });
    const glm::dvec3 summitDirection = refineLocalHighestSummitDirection(
        relief, radiusMeters, highestPeakColumn ? directionOfColumn(*highestPeakColumn) : equatorDirection);
    constexpr double summitYawRadians = 0.35;

    // 04. Canyon: highest-scoring StratifiedFluvialIncision archetype site (or warm sedimentary dry plateau).
    const auto canyonPin = findTopArchetypePinDirection(
        archetypeCatalog, engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision);
    const auto canyonFallback = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        if (!isDryColumn(columnIndex)) {
            return -std::numeric_limits<double>::infinity();
        }
        const double elevation = columns->elevationMeters[columnIndex];
        return (elevation > 200.0 && elevation < 1'500.0)
                   ? (columns->surfaceTemperatureKelvin[columnIndex] + elevation * 0.05)
                   : -std::numeric_limits<double>::infinity();
    });
    const glm::dvec3 canyonDirection =
        canyonPin.value_or(canyonFallback ? directionOfColumn(*canyonFallback) : summitDirection);

    // 05. Coastline: bisect liquid-ocean/dry-cliff Voronoi edge to shallow shelf facing obliquely inland.
    const detail::ResolvedCoastlineAnchor coastlineAnchor =
        detail::resolveCoastlineTourAnchor(*columns, planetary, equatorDirection);
    const glm::dvec3 coastlineDirection = coastlineAnchor.landingDirectionUnit;
    const double coastlineYawRadians = coastlineAnchor.yawRadians;

    // 06. Underwater Reef: shallow clear biogenic carbonate shelf (6..30 m depth) viewed steeply downward at noon.
    const auto shallowReefColumn = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        if (columnIndex >= waterDepths.size()) {
            return -std::numeric_limits<double>::infinity();
        }
        const double depthMeters = static_cast<double>(waterDepths[columnIndex]);
        const double iceFraction = columnIndex < surfaceIce.size() ? static_cast<double>(surfaceIce[columnIndex]) : 0.0;
        if (depthMeters < 6.0 || depthMeters > 30.0 || iceFraction > 0.02) {
            return -std::numeric_limits<double>::infinity();
        }
        return 100.0 - std::abs(depthMeters - 12.0) * 2.5 +
               std::clamp((columns->surfaceTemperatureKelvin[columnIndex] - 285.0) * 0.5, -5.0, 10.0);
    });
    const glm::dvec3 underwaterDirection =
        shallowReefColumn ? directionOfColumn(*shallowReefColumn) : coastlineDirection;

    // 07. Deep Night: rock pillar monoliths under true astronomical midnight (stars + Milky Way + moonlight).
    const glm::dvec3 nightDirection =
        findTopArchetypePinDirection(archetypeCatalog,
                                     engine::terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField)
            .value_or(canyonDirection);

    // 08. Arid Desert: zero-vegetation, zero-ice, low-moisture dry cratered/subtropical highland.
    const auto desertPin = findTopArchetypePinDirection(
        archetypeCatalog, engine::terrainArchetypes::ArchetypeIdentifier::BolideImpactField);
    const auto desertFallback = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        if (!isDryColumn(columnIndex) || (columnIndex < surfaceIce.size() && surfaceIce[columnIndex] > 0.01f)) {
            return -std::numeric_limits<double>::infinity();
        }
        const double vegetationPenalty =
            columnIndex < columns->vegetationCarbonMassKilograms.size()
                ? std::min(columns->vegetationCarbonMassKilograms[columnIndex] * 1.0e-8, 50.0)
                : 0.0;
        return columns->surfaceTemperatureKelvin[columnIndex] - vegetationPenalty;
    });
    const glm::dvec3 desertDirection =
        desertPin.value_or(desertFallback ? directionOfColumn(*desertFallback) : canyonDirection);

    // 09. Glacial Icefield: walkable glacial snowfield/trough vantage (high-albedo snowpack vs HDR bloom threshold).
    const auto glacierPin = findTopArchetypePinDirection(
        archetypeCatalog, engine::terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough);
    const auto glacierFallback = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        if (!isDryColumn(columnIndex) || columnIndex >= surfaceIce.size()) {
            return -std::numeric_limits<double>::infinity();
        }
        return static_cast<double>(surfaceIce[columnIndex]) * 100.0 -
               columns->surfaceTemperatureKelvin[columnIndex] * 0.1;
    });
    const glm::dvec3 glacierFeatureDirection =
        glacierPin.value_or(glacierFallback ? directionOfColumn(*glacierFallback) : poleDirection);
    const glm::dvec3 glacierDirection =
        detail::findWalkableVantageNearFeature(relief, radiusMeters, glacierFeatureDirection, 200.0, 0.42);

    // 10. Prismatic Basalt Cliffs: walkable terrace on the mafic cooling-column massif facing sunlit rock escarpments.
    const auto basaltColumn = selectHighestScoringColumn([&](std::uint32_t columnIndex) noexcept {
        if (!isDryColumn(columnIndex)) {
            return -std::numeric_limits<double>::infinity();
        }
        const double edifice = columnIndex < columns->maficVolcanicEdificeThicknessMeters.size()
                                   ? columns->maficVolcanicEdificeThicknessMeters[columnIndex]
                                   : 0.0;
        return edifice * 2.0 + columns->brittleDamage[columnIndex] * 100.0;
    });
    const glm::dvec3 basaltFeatureDirection = basaltColumn ? directionOfColumn(*basaltColumn) : summitDirection;
    const glm::dvec3 basaltDirection =
        detail::findWalkableVantageNearFeature(relief, radiusMeters, basaltFeatureDirection, 1'000.0, 0.42);

    double minimumMonotonicElapsedSeconds = 0.0;
    std::vector<ResolvedTourStopPose> stops;
    stops.reserve(planetTourStopCount);

    const auto appendStop = [&](std::uint32_t stopIndex, std::string identifier, std::string displayTitle,
                                TourSolarLightingTarget lightingTarget, const glm::dvec3& unitDirection,
                                std::optional<double> explicitYawRadians, double sunAzimuthOffsetRadians,
                                double pitchRadians, double scenicAltitudeMeters, std::string summary) {
        const detail::SurfaceSiteMetrics site = detail::measureSurfaceSite(relief, radiusMeters, unitDirection);
        const detail::SolarTimeSolution solar = detail::solveMonotonicSolarTimeForSite(
            snapshot.sample->time, astronomySeed, unitDirection, lightingTarget, minimumMonotonicElapsedSeconds);
        minimumMonotonicElapsedSeconds = solar.localElapsedSeconds + 600.0;
        const double resolvedYawRadians =
            explicitYawRadians.has_value()
                ? *explicitYawRadians
                : std::remainder(detail::computeHorizontalYawTowardDirection(unitDirection, solar.sunDirectionUnit) +
                                     sunAzimuthOffsetRadians,
                                 2.0 * std::numbers::pi);
        stops.push_back(ResolvedTourStopPose{
            .stopIndex = stopIndex,
            .stableIdentifier = std::move(identifier),
            .displayTitle = std::move(displayTitle),
            .solarLightingTarget = lightingTarget,
            .landingDirectionUnit = detail::toCoreDirection(unitDirection),
            .latitudeDegrees = site.latitudeDegrees,
            .longitudeDegrees = site.longitudeDegrees,
            .groundElevationMeters = site.groundElevationMeters,
            .waterDepthMeters = site.waterDepthMeters,
            .localElapsedSeconds = solar.localElapsedSeconds,
            .solarElevationDegrees = solar.solarElevationDegrees,
            .yawRadians = resolvedYawRadians,
            .pitchRadians = pitchRadians,
            .scenicAltitudeMeters = scenicAltitudeMeters,
            .scenicFlying = true,
            .resolutionSummary = std::move(summary),
        });
    };

    appendStop(0U, "pole", "01 POLE", TourSolarLightingTarget::PolarMaximumSun, poleDirection, std::nullopt, 0.0, -0.06,
               24.0, "High-latitude polar tangent frame facing grazing polar horizon sun");
    appendStop(1U, "equator", "02 EQUATOR", TourSolarLightingTarget::Morning, equatorDirection, 0.60, 0.0, -0.18, 36.0,
               "Equatorial multi-zone terrestrial transition");
    appendStop(2U, "summit-5km", "03 5KM SUMMIT", TourSolarLightingTarget::Morning, summitDirection, summitYawRadians,
               0.0, -0.14, 64.0, "Walkable alpine ridge overlooking highest 5km massif summit");
    appendStop(3U, "canyon", "04 CANYON", TourSolarLightingTarget::GoldenHour, canyonDirection, -0.35, 0.0, -0.20, 44.0,
               "Stratified fluvial canyon plateau at golden hour");
    appendStop(4U, "coastline", "05 COASTLINE", TourSolarLightingTarget::Morning, coastlineDirection,
               coastlineYawRadians, 0.0, -0.16, 18.0, "Sunlit coastal shelf, JONSWAP waves, and cliffs");
    appendStop(5U, "underwater", "06 UNDERWATER", TourSolarLightingTarget::Noon, underwaterDirection, 0.20, 0.0, -0.58,
               2.5, "Shallow reef refraction onto submerged seabed at noon");
    appendStop(6U, "night", "07 NIGHT", TourSolarLightingTarget::DeepNight, nightDirection, 0.55, 0.0, 0.08, 24.0,
               "Astronomical midnight stars, Milky Way, and cliff silhouettes");
    appendStop(7U, "desert", "08 DESERT", TourSolarLightingTarget::GoldenHour, desertDirection, 0.30, 0.0, -0.18, 32.0,
               "Arid zero-moisture cratered highland at golden hour");
    appendStop(8U, "glacier", "09 GLACIER", TourSolarLightingTarget::Noon, glacierDirection, 0.25, 0.0, -0.16, 48.0,
               "High-albedo glacial snowpack and blue-ice troughs at noon");
    appendStop(9U, "basalt-cliffs", "10 BASALT CLIFFS", TourSolarLightingTarget::GoldenHour, basaltDirection,
               std::nullopt, 2.35, -0.16, 36.0, "Prismatic basalt cooling columns under sunlit golden cross-light");
    return stops;
}

} // namespace derivean::application::planetTour
