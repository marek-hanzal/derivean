#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"
#include "material/constant/Materials.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::terrain {

// Samples the ordered bottom-to-top stratigraphic stack across `tri`, preserving cross-tile
// regional `unitId` continuity, genuine downstream pinch-out to 0 m, and non-regenerating
// erosional truncation when the dominant cell has cut through a unit.
void sampleStratigraphicStack(const grid::IcoGrid& grid,
                              std::span<const tectonics::CellFabric> cells,
                              const grid::TriangleSample& tri,
                              std::size_t domCell,
                              double domWeight,
                              geometry::Vec3 unitDir,
                              std::array<tectonics::StratigraphicUnit, tectonics::MaxStratigraphicUnits>& outStrata,
                              uint8_t& outCount,
                              uint32_t& outTruncatedUnitId,
                              float& outSurfaceCompetence,
                              float& outMaxContrast);

// Maps a stratigraphic unit (including metamorphic P-T, contact-metamorphic intrusive pulses,
// and hydrothermal alteration) to its authoritative physical voxel lithology.
material::Material stratigraphicMaterialOf(const tectonics::StratigraphicUnit& unit);

} // namespace derivean::terrain
