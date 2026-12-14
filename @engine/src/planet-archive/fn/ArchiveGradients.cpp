#include "planet-archive/fn/ArchiveGradients.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include <algorithm>
#include <concepts>
#include <functional>
#include <utility>

namespace derivean::engine::planetArchive {
namespace {
using Quantity = world::MaterialFieldQuantity;

// Archive tags belong to format version 2. A change to the world enum needs an explicit mapping.
static_assert(static_cast<int>(Quantity::componentMass) == 0 && static_cast<int>(Quantity::internalEnergy) == 1 &&
              static_cast<int>(Quantity::momentumX) == 2 && static_cast<int>(Quantity::momentumY) == 3 &&
              static_cast<int>(Quantity::momentumZ) == 4);
static_assert(std::same_as<decltype(world::MaterialFieldGradient::component), std::uint32_t>);

auto key(const world::MaterialFieldGradient& gradient) {
    return std::pair{gradient.quantity, gradient.component};
}
} // namespace

bool validArchiveGradients(std::span<const world::MaterialFieldGradient> gradients,
                           std::span<const world::ComponentMass> components) {
    const auto validGradient = [&](const auto& gradient) {
        const auto& [quantity, component, derivative] = gradient;
        if (quantity < Quantity::componentMass || quantity > Quantity::momentumZ ||
            derivative == world::Vector3Double{} || !world::finitePosition(derivative)) {
            return false;
        }
        return quantity == Quantity::componentMass
                   ? std::ranges::binary_search(components, component, {}, &world::ComponentMass::component)
                   : component == 0;
    };
    return std::ranges::all_of(gradients, validGradient) &&
           std::ranges::adjacent_find(gradients, std::greater_equal{}, key) == gradients.end();
}

void appendArchiveGradients(std::vector<std::byte>& bytes, std::span<const world::MaterialFieldGradient> gradients) {
    for (const auto& [quantity, component, derivative] : gradients) {
        number::append(bytes, static_cast<std::uint8_t>(quantity));
        number::append(bytes, component);
        number::appendVector(bytes, derivative);
    }
}

world::MaterialFieldGradient takeArchiveGradient(std::span<const std::byte>& bytes) {
    return {static_cast<Quantity>(number::take<std::uint8_t>(bytes)), number::take<std::uint32_t>(bytes),
            number::takeVector(bytes)};
}

} // namespace derivean::engine::planetArchive
