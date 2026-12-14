#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <filesystem>

namespace derivean::engine::test::voxelReplay {
enum class Site { referenceMeridian, northPole };
enum class Visit { record, compare, compareAfterZoom };

[[nodiscard]] world::Vector3Double siteSurface(const planetRun::Snapshot& snapshot, Site site);
void reportSurfaceMotion(const planetRun::Snapshot& initial, const planetRun::Snapshot& moving);
void visitPlanet(const std::filesystem::path& directory, const std::shared_ptr<const planetRun::Snapshot>& snapshot,
                 voxelStream::RegionStream& stream, Site site, std::uint64_t selection, Visit visit);
} // namespace derivean::engine::test::voxelReplay
