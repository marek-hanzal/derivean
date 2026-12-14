#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <filesystem>

namespace derivean::engine::test::voxelReplay {
enum class Site { referenceMeridian, northPole };

void visitPlanet(const std::filesystem::path& directory, const std::shared_ptr<const planetRun::Snapshot>& snapshot,
                 voxelStream::RegionStream& stream, Site site, std::uint64_t selection, bool record);
} // namespace derivean::engine::test::voxelReplay
