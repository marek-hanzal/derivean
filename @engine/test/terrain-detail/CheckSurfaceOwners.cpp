#include "CheckSurfacePage.hpp"
#include "SurfaceOwnerControls.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include <cstdio>
#include <set>
#include <tuple>

namespace derivean::engine::test::terrainChecks {
void checkSurfaceOwners() {
    const auto coverage = buildOwnerPage();
    const auto& column = *coverage.source.material;
    terrainStream::SurfaceSet admitted;
    std::set<std::uint32_t> owners;
    const auto opticalInput = [](const auto& state) {
        require(state.components.size() == 1, "unexpected iron mixture");
        const auto& phases = state.components.front();
        return std::tuple{phases.component, state.temperatureKelvin, phases.solidVolumeCubicMeters,
                          phases.liquidVolumeCubicMeters};
    };
    const auto reference = opticalInput(column.at(0));
    std::size_t bound = 0, faces = 0;
    for (const auto lower : ownerTileOrigins) {
        require(terrainDetail::surfacePageOrigin(lower) == voxelGrid::VoxelIndex{}, "owner control spans pages");
        require(terrainStream::addSurface(admitted, std::make_shared<const terrainDetail::SurfaceTile>(
                                                        checked(terrainDetail::buildSurfaceTile(coverage, lower)))),
                "real owner page failed admission");
        const auto& tile = *admitted.tiles.back();
        bound += terrainDetail::surfaceTextureBound(*tile.geometry);
        faces += tile.faceCount;
        for (const auto& cell : tile.geometry->cells) {
            require(cell.exposureCount == 1 && cell.exposedFaces == 63, "disconnected cell changed owner or mask");
            const auto owner = tile.geometry->exposures.at(cell.firstExposure).point;
            require(cell.volumePointPlusOne == owner + 1, "disconnected cell changed volume source");
            require(opticalInput(column.at(owner)) == reference && owners.insert(owner).second,
                    "expected one identical optical state and a distinct owner per cell");
            const voxelGrid::VoxelIndex index{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                                              lower.coordinateZ + cell.offsetZ};
            const auto slot = static_cast<std::uint32_t>(owners.size() - 1);
            for (std::uint32_t ordinal = 0; ordinal < 6; ++ordinal) {
                const auto word = terrainDetail::packSurfaceFace({}, index, ordinal, slot);
                require(slot < 2048 ? word && *word / 2097152 == slot : !word,
                        "page slot aliases a different owner with the same texture");
            }
        }
        require(bound == owners.size() && faces == 6 * bound, "page owner bound is not conservative");
        if (lower == ownerTileOrigins[3] || lower == ownerTileOrigins.back()) {
            const bool last = lower == ownerTileOrigins.back();
            const auto stride = terrainDetail::surfaceFaceStrideBytes(bound);
            const auto atlasBytes = terrainDetail::surfaceAtlasBytes(bound);
            require(admitted.faceBytes == stride * faces && admitted.atlasBytes == atlasBytes,
                    "incorrect publication charge");
            require(atlasBytes == (last ? 81920 : 73728), "page lost the independent source channel");
            require(bound == (last ? 2049 : 2048) && stride == (last ? 16 : 4),
                    "page failed to widen when the last owner arrived");
            std::printf("S10c | one S04 optical state | %zu owners, %zu faces, %zu atlas bytes, %zu instance bytes\n",
                        bound, faces, atlasBytes, stride * faces);
        }
    }
}
} // namespace derivean::engine::test::terrainChecks
