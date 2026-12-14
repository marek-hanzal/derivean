#pragma once
#include "planet-view/schema/Projection.hpp"
#include "planet-view/schema/Ray.hpp"
#include "planet-view/schema/Source.hpp"
#include "planet/map/schema/MapMarker.hpp"

namespace derivean::application {
[[nodiscard]] MapMarker projectMapObserver(const engine::planetView::Source& source,
                                           const engine::planetView::Projection& projection,
                                           const engine::planetView::Ray& observer);
} // namespace derivean::application
