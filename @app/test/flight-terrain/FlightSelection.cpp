#include "flight-terrain/FlightControls.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"

namespace derivean::application::test::flightTerrain {
void checkSelection(const engine::voxelStream::Frame& frame, const FlightView& view, const Coverage& coverage,
                    bool visible, bool hasCrossing) {
    namespace collision = engine::voxelCollision;
    const auto& source = frame.source;
    using Sample = engine::seededPlanet::Store::Sample;
    LocalTerrainFrame local{};
    local.snapshot = std::make_shared<const engine::planetRun::Snapshot>(
        view.revision.runIdentity, std::make_shared<const Sample>(Sample{source.matter, view.revision.time, {}}),
        engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(source.material->size()),
        world::SurfaceReference{});
    local.flight = view;
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    auto publication = std::make_shared<engine::terrainStream::TerrainFrame>();
    publication->view = view;
    publication->snapshot = local.snapshot;
    publication->coverage = std::make_shared<const Coverage>(coverage);
    publication->visibleRegions.resize(coverage.regions.size());
    std::iota(publication->visibleRegions.begin(), publication->visibleRegions.end(), 0);
    local.flightSource = publication;
    local.flightTerrain = prepare(coverage);
    const auto coarse = readLocalTerrainRay(local, ray);
    require(coarse.matter && hasCrossing == !coarse.matter->crossings.empty() && !coarse.selection.contact &&
                coarse.selection.status == collision::CollisionStatus::unavailable,
            "coarse exterior supplied a native pick");
    local.terrain = std::make_shared<const engine::voxelStream::Frame>(frame);
    auto detailed = std::make_shared<engine::terrainStream::TerrainFrame>(*publication);
    detailed->nativeFrame = local.terrain;
    local.flightSource = std::move(detailed);
    local.flightTerrain = prepare(coverage, &frame, local.flightTerrain.get());
    local.appearance = local.flightTerrain->native;
    const auto combined = readLocalTerrainRay(local, ray);
    require(combined.collision.contact && combined.selection.contact.has_value() == visible,
            "CPU selection differs from the authored first interface");
}
} // namespace derivean::application::test::flightTerrain
