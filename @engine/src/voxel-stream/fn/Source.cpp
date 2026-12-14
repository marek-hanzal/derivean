#include "voxel-stream/fn/Source.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::voxelStream {
std::optional<Source> sourceFrom(std::shared_ptr<const planetRun::Snapshot> snapshot) {
    if (!snapshot || !snapshot->sample || !snapshot->sample->matter || !snapshot->sample->matter->fields ||
        !snapshot->material.belongsTo(snapshot->sample->matter->fields)) {
        return std::nullopt;
    }
    const auto* material = &snapshot->material;
    return Source{planetRun::describeRevision(*snapshot), snapshot->sample->matter,
                  std::shared_ptr<const planetRun::MaterialColumn>(std::move(snapshot), material)};
}
} // namespace derivean::engine::voxelStream
