#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/LiveMesoElevationChannel.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalPreservedImpactBasinRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <variant>
#include <vector>

namespace derivean::engine::test {

// Verifies Deep Review #849 Item 8 (Live Meso elevation channel propagated uniformly across CPU ground sampling,
// landing, flight floor clearance, aim-teleport, collision tile, and safe provider clear) and Item 9 (shared preserved
// impact basin relief profile continuity).
[[nodiscard]] inline bool checkLiveMesoElevationAndBasinParity() {
    using namespace derivean::engine::surfaceExplorer;
    constexpr double planetRadiusMeters = defaultPlanetReferenceRadiusMeters;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(
        grid, planetRadiusMeters, std::vector<double>(grid->totalCellCount, 120.0), {}, {}, true));

    double injectedMesoDeltaMeters = 85.0;
    auto liveMesoChannel = std::make_shared<LiveMesoElevationChannel>();
    liveMesoChannel->setSamplerProvider([&injectedMesoDeltaMeters]() {
        surfaceInspection::LiveMesoInspectionSampler sampler{};
        sampler.context = &injectedMesoDeltaMeters;
        sampler.sampleElevationDeltaAtDirectionMeters = [](const void* rawContext, glm::dvec3,
                                                           double& elevationDeltaOut) noexcept -> bool {
            elevationDeltaOut = *static_cast<const double*>(rawContext);
            return true;
        };
        return sampler;
    });

    const SurfaceRelief reliefWithMeso{
        .planetaryCells = planetary,
        .liveMesoElevation = liveMesoChannel,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const SurfaceRelief reliefWithoutMeso{
        .planetaryCells = planetary,
        .baseRevision = 1U,
        .revision = 1U,
    };

    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));

    const double baseGroundMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, &reliefWithoutMeso);
    const double upliftedGroundMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, &reliefWithMeso);
    if (std::abs((upliftedGroundMeters - baseGroundMeters) - 85.0) > 1.0e-4) {
        std::fprintf(stderr, "[FAIL] LiveMesoElevationParity: ground delta mismatch (base=%.3f meso=%.3f)\n",
                     baseGroundMeters, upliftedGroundMeters);
        return false;
    }

    // 1. Flight substep must respect the +85 m Meso uplift floor and never clip below upliftedGround + clearance.
    SurfaceExplorer lowFlyer = explorer;
    lowFlyer.flying = true;
    lowFlyer.altitudeMeters = 20.0;
    lowFlyer.absoluteFlightElevationMeters = baseGroundMeters + 20.0;
    double remainingSeconds = 1.0 / 60.0;
    advanceSurfaceExplorerFlightSubstep(lowFlyer, &reliefWithMeso, planetRadiusMeters, baseGroundMeters + 20.0,
                                        baseGroundMeters, glm::dvec2{0.0, 0.0}, -50.0, maximumSurfaceAltitudeMeters,
                                        remainingSeconds);
    const double expectedMinimumFeet = upliftedGroundMeters + flightMinimumGroundClearanceMeters;
    if (lowFlyer.absoluteFlightElevationMeters < expectedMinimumFeet - 1.0e-4) {
        std::fprintf(stderr,
                     "[FAIL] LiveMesoElevationParity: flight floor ignored Meso uplift (feet=%.3f expected>=%.3f)\n",
                     lowFlyer.absoluteFlightElevationMeters, expectedMinimumFeet);
        return false;
    }

    // 2. Aim teleport looking down at the Meso-uplifted floor must resolve hit support at base + 85 m.
    SurfaceExplorer aimFlyer = explorer;
    aimFlyer.flying = true;
    aimFlyer.altitudeMeters = 450.0;
    aimFlyer.pitchRadians = -60.0 * (std::numbers::pi / 180.0);
    const auto aimDestination = resolveSurfaceAimTeleport(aimFlyer, &reliefWithMeso, planetRadiusMeters);
    if (!aimDestination || std::abs((aimDestination->hitSupportElevationMeters - baseGroundMeters) - 85.0) > 0.25) {
        std::fprintf(stderr, "[FAIL] LiveMesoElevationParity: aim teleport missed Meso uplift (hit=%.3f base=%.3f)\n",
                     aimDestination ? aimDestination->hitSupportElevationMeters : -9999.0, baseGroundMeters);
        return false;
    }

    // 3. Collision tile corner heights must match the Meso uplift delta.
    const SurfaceCollisionTile baseTile =
        readSurfaceCollisionTile(explorer, &reliefWithoutMeso, planetRadiusMeters, glm::ivec2{0, 0});
    const SurfaceCollisionTile mesoTile =
        readSurfaceCollisionTile(explorer, &reliefWithMeso, planetRadiusMeters, glm::ivec2{0, 0});
    if (!std::holds_alternative<float>(baseTile) || !std::holds_alternative<float>(mesoTile)) {
        std::fprintf(stderr, "[FAIL] LiveMesoElevationParity: expected uniform elevation collision tile\n");
        return false;
    }
    const double baseTileMeters = static_cast<double>(std::get<float>(baseTile));
    const double mesoTileMeters = static_cast<double>(std::get<float>(mesoTile));
    if (std::abs((mesoTileMeters - baseTileMeters) - 85.0) > 0.05) {
        std::fprintf(stderr, "[FAIL] LiveMesoElevationParity: collision tile delta mismatch (base=%.3f meso=%.3f)\n",
                     baseTileMeters, mesoTileMeters);
        return false;
    }

    // 4. Negative incision (-55 m) and clearing the provider cleanly revert ground elevation without dangling state.
    injectedMesoDeltaMeters = -55.0;
    const double incisedGroundMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, &reliefWithMeso);
    liveMesoChannel->setSamplerProvider({});
    const double clearedGroundMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, &reliefWithMeso);
    if (std::abs((incisedGroundMeters - baseGroundMeters) - (-55.0)) > 1.0e-4 ||
        std::abs(clearedGroundMeters - baseGroundMeters) > 1.0e-4) {
        std::fprintf(stderr,
                     "[FAIL] LiveMesoElevationParity: incision/clear fallback failed (incision=%.3f cleared=%.3f)\n",
                     incisedGroundMeters, clearedGroundMeters);
        return false;
    }

    // 5. Shared preserved impact basin relief (Item 9): deep bowl (-190 m cap), raised rim, smooth 0.0 outer boundary.
    const double centerDeltaMeters =
        terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(1.0, 12'000.0, 0.0);
    const double floorDeltaMeters =
        terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(1.0, 4'500.0, 0.05);
    const double rimDeltaMeters =
        terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(1.0, 8'000.0, 0.62);
    const double outerEdgeDeltaMeters =
        terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(1.0, 8'000.0, 0.99);
    const double outsideDeltaMeters =
        terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(1.0, 8'000.0, 1.0);
    if (!(floorDeltaMeters < -100.0) || !(centerDeltaMeters < -100.0) || !(rimDeltaMeters > 20.0) ||
        !(std::abs(outerEdgeDeltaMeters) < 1.0e-3) || outsideDeltaMeters != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] LiveMesoElevationParity: preserved impact basin profile invalid (center=%.2f floor=%.2f "
                     "rim=%.2f edge=%.4f)\n",
                     centerDeltaMeters, floorDeltaMeters, rimDeltaMeters, outerEdgeDeltaMeters);
        return false;
    }

    std::printf("  [live-meso-elevation-parity] PASS uplift=+%.1fm incision=%.1fm tileDelta=+%.1fm basinFloor=%.1fm "
                "rim=+%.1fm\n",
                upliftedGroundMeters - baseGroundMeters, incisedGroundMeters - baseGroundMeters,
                mesoTileMeters - baseTileMeters, floorDeltaMeters, rimDeltaMeters);
    return true;
}

} // namespace derivean::engine::test
