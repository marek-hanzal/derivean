#pragma once

#include "matter/schema/MaterialFields.hpp"

#include <cstddef>
#include <expected>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

[[nodiscard]] std::expected<void, std::string> appendArchiveMatter(std::vector<std::byte>& bytes,
                                                                   const world::MaterialFields& fields);

[[nodiscard]] std::expected<std::shared_ptr<const world::MaterialFields>, std::string> takeArchiveMatter(
    std::span<const std::byte>& bytes);

} // namespace derivean::engine::planetArchive
