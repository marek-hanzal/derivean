#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter/schema/ComponentMass.hpp"
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::engine::planetArchive {

constexpr std::size_t gradientRecordBytes = 29;

[[nodiscard]] bool validArchiveGradients(std::span<const world::MaterialFieldGradient> gradients,
                                         std::span<const world::ComponentMass> components);
void appendArchiveGradients(std::vector<std::byte>& bytes, std::span<const world::MaterialFieldGradient> gradients);
// The caller has verified that bytes contains one complete record.
[[nodiscard]] world::MaterialFieldGradient takeArchiveGradient(std::span<const std::byte>& bytes);

} // namespace derivean::engine::planetArchive
