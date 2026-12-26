#include "column-tectonics/fn/GatherCrustalAdvectionTransfers.hpp"

namespace derivean::simulation::columnTectonics::detail {

CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfers(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                std::uint32_t columnIndex,
                                                                const CrustalAdvectionWorkspace& workspace,
                                                                const CrustalAdvectionSubstepFlags& substepFlags,
                                                                std::uint8_t globalActiveLithologyMask) noexcept {
    return gatherCellCrustalAdvectionTransfersInline(grid, columnIndex, workspace, substepFlags,
                                                     globalActiveLithologyMask);
}

} // namespace derivean::simulation::columnTectonics::detail
