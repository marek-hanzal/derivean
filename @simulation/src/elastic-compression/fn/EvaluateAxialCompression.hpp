#pragma once

#include "elastic-compression/schema/AxialCompressionInput.hpp"
#include "elastic-compression/schema/AxialCompressionResponse.hpp"

#include <optional>

namespace derivean::simulation::elasticCompression {

// Uniaxial small strain with free lateral expansion. Compression is positive.
[[nodiscard]] std::optional<AxialCompressionResponse> evaluateAxialCompression(AxialCompressionInput input) noexcept;

} // namespace derivean::simulation::elasticCompression
