#pragma once

#include <nlohmann/json_fwd.hpp>

namespace derivean::engine::planetView {
struct SurfaceCausalAttribution;
} // namespace derivean::engine::planetView

namespace derivean::application {

[[nodiscard]] nlohmann::json describeSurfaceCausalAttribution(
    const engine::planetView::SurfaceCausalAttribution& attribution);

} // namespace derivean::application
