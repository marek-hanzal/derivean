#pragma once
#include "planet-view/schema/Projection.hpp"
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/Source.hpp"
#include "planet-view/schema/View.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetView {
inline constexpr double minimumZoom = 0.25;
inline constexpr double maximumZoom = 32;

[[nodiscard]] Scale scaleFor(Layer layer);

// Set view.section to this result to enter or turn the cut. Reset it to restore the globe.
[[nodiscard]] std::expected<Section, std::string> makeSection(const Source& source, const View& view,
                                                              double angleRadians);

// Apply once when editing the view, before projection. A zoom change preserves the selected screen position.
void adjustSectionZoom(const Source& source, const View& previous, View& next);

[[nodiscard]] std::expected<Projection, std::string> project(const Source& source, const View& view,
                                                             double aspectRatio);

// Coordinates run from 0 to 1 from the top left of the planet viewport. Aspect ratio is width / height.
[[nodiscard]] std::expected<Selection, std::string> pick(const Source& source, const View& view, double aspectRatio,
                                                         double horizontal, double vertical);

[[nodiscard]] std::expected<Selection, std::string> atDepth(const Source& source, const Selection& selection,
                                                            double depthMeters);

// Read the same point and, in request order, axis-aligned cubes centered at that exact XYZ.
[[nodiscard]] std::expected<Reading, std::string> inspect(const Source& source, const Selection& selection,
                                                          std::span<const double> halfWidthsMeters = {});
} // namespace derivean::engine::planetView
