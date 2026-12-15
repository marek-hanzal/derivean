#include "voxel-render/fn/FitFlightTerrain.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"

namespace derivean::render {
namespace {
bool fits(const FlightTerrain& terrain, const engine::camera::FlightView& view, unsigned width, unsigned height) {
    std::size_t remaining = flightBudgetBytes;
    std::size_t buffers = 0;
    const auto reserve = [&](const std::shared_ptr<const VoxelTerrain>& appearance) {
        if (!appearance || !faceCount(*appearance)) {
            return true;
        }
        const auto bytes = voxelStorageBytes(*appearance);
        if (++buffers > maximumFlightBuffers || bytes > remaining) {
            return false;
        }
        remaining -= bytes;
        return true;
    };
    if (!reserve(terrain.native)) {
        return false;
    }
    for (const auto& page : terrain.pages) {
        if (!reserve(page.appearance)) {
            return false;
        }
    }
    if (!buffers) {
        return true;
    }
    if (!fitsFlightAttachments(width, height, remaining)) {
        return false;
    }
    remaining -= width * height * flightAttachmentBytesPerPixel;
    // In the usual case no second clip pass is needed. Near the limit use the actual
    // eye-relative triangle count, exactly as the upload does.
    std::size_t capacity = remaining / sizeof(FlightTriangle);
    std::size_t count = 0;
    for (const auto& region : terrain.regions) {
        if (!region || !region->source) {
            return true; // Leave malformed data to the normal validation path.
        }
        count += region->triangles.size();
    }
    if (count <= capacity / maximumClippedTriangles) {
        return true;
    }
    for (const auto& region : terrain.regions) {
        const auto size = requiresEyeCoordinates(view, *region->source) ? clipFlightRegion(view, *region).size()
                                                                        : region->triangles.size();
        if (size > capacity) {
            return false;
        }
        capacity -= size;
    }
    return true;
}
} // namespace

std::shared_ptr<const FlightTerrain> fitFlightTerrain(const std::shared_ptr<const FlightTerrain>& terrain,
                                                      const engine::camera::FlightView& view, unsigned width,
                                                      unsigned height) {
    if (!terrain || !width || !height || fits(*terrain, view, width, height)) {
        return terrain;
    }
    auto exterior = std::make_shared<FlightTerrain>();
    exterior->revision = terrain->revision;
    exterior->regions = terrain->regions;
    exterior->interfaces = terrain->interfaces;
    exterior->lightSurfaces = terrain->lightSurfaces;
    return exterior;
}
} // namespace derivean::render
