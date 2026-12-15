#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "matter/schema/PointProperties.hpp"
#include <expected>
#include <memory>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] std::span<const ComponentMass> pointComponents(const MaterialFields& fields, std::size_t point);
[[nodiscard]] PointProperties pointProperties(const MaterialFields& fields, std::uint32_t point);
[[nodiscard]] std::expected<std::shared_ptr<const MaterialFields>, std::string> assembleMaterialFields(
    std::span<const MaterialPointInput> input, std::uint64_t revision);
[[nodiscard]] std::size_t materialStorageBytes(const MaterialFields& fields);
[[nodiscard]] std::size_t fieldPayloadBytes(const MaterialFields& fields);
} // namespace derivean::world
