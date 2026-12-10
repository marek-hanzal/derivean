#pragma once

#include "granular-surface-fixture/schema/AxialCell.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::granularSurfaceLab {

[[nodiscard]] double granularLabInclineGrade() noexcept;
[[nodiscard]] std::vector<double> makeGranularLabBed(std::span<const AxialCell> cells, double downhillEastGrade);

} // namespace derivean::simulation::granularSurfaceLab
