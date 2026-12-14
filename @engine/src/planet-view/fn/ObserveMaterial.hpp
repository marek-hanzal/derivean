#pragma once
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/Selection.hpp"
#include "planet-view/schema/Source.hpp"

namespace derivean::engine::planetView {
[[nodiscard]] std::optional<MaterialObservation> observeMaterial(const Source& source, const Selection& selection,
                                                                 const Reading& reading);
} // namespace derivean::engine::planetView
