#pragma once
#include "world-layout/fn/PatchGeometry.hpp"
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

// Assembly validates geometry and coverage of every existing owner before publication.
[[nodiscard]] bool assignLayout(MaterialInventory& inventory, VolumeAddress root, MaterialLayout layout);
[[nodiscard]] MaterialRegion regionOf(const MaterialView& view, const MaterialFill* fill,
                                      std::optional<PartIdentity> body = {});
[[nodiscard]] MaterialRegion stratumRegion(const MaterialView& view, std::size_t ordinal);
// The same half-open walls locate an inserted parcel and its recorded transfer.
[[nodiscard]] std::optional<Vector3Double> localPointInCube(const MetricCube& cube, Vector3Double positionMeters);
// A depth probe already resolved the displaced owner. Keep its half-open
// cut when looking up local inserts, even if the Cartesian centre rounded.
[[nodiscard]] MaterialRegion materialWithinView(const MaterialView& view, Vector3Double positionMeters);
[[nodiscard]] std::optional<double> specificInternalEnergyInRegion(const MaterialInventory& inventory,
                                                                   const MaterialRegion& region);
[[nodiscard]] MaterialRegion materialAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters);
[[nodiscard]] std::optional<double> specificInternalEnergyAtPoint(const MaterialInventory& inventory,
                                                                  Vector3Double positionMeters);
} // namespace derivean::world
