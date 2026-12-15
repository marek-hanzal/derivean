#pragma once
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-stream/fn/Source.hpp"

namespace derivean::engine::test {
void checkFlightContinuation();
void checkDistantSequence();
void checkSurfaceStream();

inline terrainStream::TerrainStream::Snapshot streamSnapshot(const voxelStream::Source& source, std::uint64_t identity,
                                                             simulation::gravity::GravityMechanics gravity = {},
                                                             world::SurfaceReference reference = {}) {
    using Sample = seededPlanet::Store::Sample;
    return std::make_shared<const planetRun::Snapshot>(
        identity, std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}}),
        planetRun::MaterialColumn::States(source.material->begin(), source.material->end()), std::move(gravity),
        std::vector<std::size_t>(source.material->size()), std::move(reference));
}

inline terrainStream::TerrainStatus settled(terrainStream::TerrainStream& stream) {
    terrainStream::TerrainStatus status;
    waitUntil(
        "flight publication timeout",
        [&] {
            status = stream.read();
            return !status.pending;
        },
        std::chrono::seconds(10));
    return status;
}

inline auto receive(terrainStream::TerrainStream& stream, const terrainStream::TerrainStream::Snapshot& snapshot,
                    const camera::FlightView& view) {
    planetChecks::accept(stream.request(snapshot, view));
    auto status = settled(stream);
    require(status.error.empty(), status.error);
    const auto& frame = status.frame;
    require(frame && frame->snapshot == snapshot && frame->view == view && frame->coverage &&
                frame->coverage->source == *voxelStream::sourceFrom(snapshot),
            "flight frame mixed a camera or source");
    return status.frame;
}
} // namespace derivean::engine::test
