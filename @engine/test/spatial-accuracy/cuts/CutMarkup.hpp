#pragma once

#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <iosfwd>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy::cuts {
inline constexpr int cutsPerMeter = 40;

[[nodiscard]] double planeOffsetMeters(int cut);
[[nodiscard]] std::string decimal(double value, int decimals);
[[nodiscard]] world::SectionPlane verticalCut(double minimumX, double maximumX, double minimumZ, double maximumZ,
                                              double offsetMeters);
[[nodiscard]] world::SectionReading checkedSection(const world::MatterView& view, const world::SectionPlane& plane);
void beginCut(std::ostream& page, std::string_view fixture, const world::MatterView& view,
              const world::SectionPlane& plane, std::string_view measurement, bool initial);
void beginPlot(std::ostream& page, const world::SectionPlane& plane, std::string_view title);
void endPlot(std::ostream& page, const world::SectionPlane& plane, std::optional<double> indexBoundaryMeters = {});
void writePatches(std::ostream& page, const world::SectionReading& reading, std::string_view style,
                  std::optional<bool> thinLayer = {});
} // namespace derivean::engine::test::spatialAccuracy::cuts
