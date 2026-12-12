#pragma once
#include "world-contact/fn/Window.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/schema/SpatialPiece.hpp"

namespace derivean::world {
std::vector<SpatialPiece> piecesIn(const MaterialInventory& inventory, VolumeAddress root, const MetricCube& cube);
void clipPiece(ContactWindow& window, const MaterialInventory& inventory, const MetricCube& cube,
               const SpatialPiece& piece);
std::optional<CutPlane> touchingPlane(const MaterialLayout& layout, const MetricCube& cube, const SpatialPiece& first,
                                      const SpatialPiece& second);
} // namespace derivean::world
