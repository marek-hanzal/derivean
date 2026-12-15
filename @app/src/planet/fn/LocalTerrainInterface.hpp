#pragma once
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-view/schema/Ray.hpp"

namespace derivean::render {
struct FlightTerrain;
}

namespace derivean::application {
[[nodiscard]] bool ownsFlightInterface(const render::FlightTerrain& terrain, const engine::voxelView::Ray& ray,
                                       const engine::voxelCollision::CollisionContact& contact,
                                       const world::SurfaceCrossing& first, bool grazing);
}
