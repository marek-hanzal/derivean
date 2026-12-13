#pragma once

#include "world-balance/schema/AngularMomentum.hpp"

#include <optional>
#include <string>
#include <string_view>

namespace derivean::world {

// Each count is a signed two's-complement word, most significant byte first.
// The version pins units, order and width independently of the compiler's native layout.
[[nodiscard]] std::string encodeCount(QuantityCount count);
[[nodiscard]] std::string encodeBalance(const MaterialBalance& balance);
[[nodiscard]] std::optional<MaterialBalance> decodeBalance(std::string_view encoded);

[[nodiscard]] std::string encodeAngularMomentum(const AngularMomentum& momentum);
[[nodiscard]] std::optional<AngularMomentum> decodeAngularMomentum(std::string_view encoded);

} // namespace derivean::world
