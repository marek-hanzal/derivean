#pragma once
#include "world-advection/schema/DeliveryList.hpp"
#include "world-material/schema/MaterialView.hpp"
#include <initializer_list>

namespace derivean::world {

// Debit a detached source. Nothing received in this interval is available to another face.
bool dispatch(std::span<MaterialPortion> source, const VolumeAddress& donor, const VolumeAddress& receiver,
              unsigned exitSide, unsigned entrySide, QuantityCount mass, std::vector<Delivery>& deliveries,
              std::size_t& first, MaterialBalance& moved);
bool receiveStock(MaterialInventory& inventory, const VolumeAddress& owner, std::span<const MaterialPortion> previous,
                  std::initializer_list<DeliveryList> deliveries, std::vector<MaterialPortion>& destination);
} // namespace derivean::world
