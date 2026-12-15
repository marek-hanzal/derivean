#pragma once
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-view/schema/Ray.hpp"

namespace derivean::render {
struct FlightTerrain;
struct VoxelTerrain;
} // namespace derivean::render

namespace derivean::application {
[[nodiscard]] double flightInterfaceIncidence(const render::FlightTerrain& terrain, const engine::voxelView::Ray& ray,
                                              const world::SurfaceCrossing& first);

[[nodiscard]] bool ownsFlightInterface(const render::FlightTerrain& terrain, const engine::voxelView::Ray& ray,
                                       const engine::voxelCollision::CollisionContact& contact,
                                       const world::SurfaceCrossing& first);
[[nodiscard]] bool ownsFlightInterface(const render::FlightTerrain& terrain, const render::VoxelTerrain& geometry,
                                       std::uint32_t slot, const engine::voxelView::Ray& ray,
                                       const world::SurfaceCrossing& first);
} // namespace derivean::application
