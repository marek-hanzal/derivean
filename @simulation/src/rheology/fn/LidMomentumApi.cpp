// Workspace lifecycle, Picard state save/restore/projection helpers, and standalone solve API.
#include "rheology/fn/LidMomentumInternal.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::rheology {
namespace {

void validateFields(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                    std::span<const geometry::Vec3> target, std::span<const geometry::Vec3> velocity,
                    std::span<const LidColumnStress> columnStress, std::span<const geometry::Vec3> slabPull,
                    const LidMomentumGeometry* geometry, std::span<const double> basalDragScale = {}) {
    if (target.size() != size_t(grid.cells) || velocity.size() != target.size() || lengthSquared.size() != target.size()
        || (!columnStress.empty() && columnStress.size() != target.size())
        || (!slabPull.empty() && slabPull.size() != target.size())
        || (!basalDragScale.empty() && basalDragScale.size() != target.size())
        || (geometry && geometry->grid != &grid))
        throw std::invalid_argument("lid momentum fields do not match the grid");
    for (double length : lengthSquared)
        if (!(length >= 0.0) || !std::isfinite(length)) throw std::invalid_argument("invalid squared lid screening length");
    for (const auto& [potential, bulkLengthSquared] : columnStress)
        if (!std::isfinite(potential) || !std::isfinite(bulkLengthSquared) || bulkLengthSquared < 0.0)
            throw std::invalid_argument("invalid lid column stress");
    for (double scale : basalDragScale)
        if (!(scale > 0.0) || !std::isfinite(scale)) throw std::invalid_argument("invalid basal drag scale");
}

} // namespace

void LidMomentumWorkspaceDeleter::operator()(LidMomentumWorkspace* ws) const noexcept {
    delete ws;
}

LidMomentumWorkspacePtr makeLidMomentumWorkspace() {
    return LidMomentumWorkspacePtr(new LidMomentumWorkspace());
}

void prepareLidMomentumTeamWorkspace(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                                     LidMomentumWorkspace& ws, bool computeShear) {
    const int cells = grid.cells;
    const size_t triCount = grid.triangles.size();
    const size_t edgeCount = grid.edges.size();
    const size_t row4Groups = size_t((cells + 3) / 4);
    const size_t blocks = size_t(lidBlockCount(cells));
    const size_t partialStride = (blocks + 15u) & ~size_t(15u);
    ws.assembledLenSq.resize(size_t(cells));
    ws.invLengthSquared.resize(size_t(cells));
    ws.evalInvLenSq.resize(size_t(cells));
    ws.cellChanged.resize(size_t(cells));
    ws.triangles.resize(triCount);
    ws.triChanged.resize(triCount);
    ws.triDeltaStress.resize(triCount);
    ws.edgeBlocks.resize(edgeCount);
    ws.rows.resize(size_t(cells));
    ws.rows4F32.resize(row4Groups);
    ws.invDiagF32.resize(size_t(cells));
    ws.tangentVelocity.resize(size_t(cells));
    ws.bestTangentVelocity.resize(size_t(cells));
    ws.partialScalar.resize(2 * partialStride);
    ws.cellErrorSq.resize(size_t(cells));
    ws.applied.resize(size_t(cells));
    ws.residual.resize(size_t(cells));
    ws.direction.resize(size_t(cells));
    ws.preconditioned.resize(size_t(cells));
    ws.triStrain.resize(triCount);
    if (computeShear) ws.squared.resize(triCount);
    else ws.squaredNoShear.resize(triCount);
    ws.mg.ensure(geometry.multigrid);
}

void saveLidBestTangentVelocity(LidMomentumWorkspace& ws, core::Workers* workers) {
    const int n = int(ws.tangentVelocity.size());
    ws.bestTangentVelocity.resize(size_t(n));
    core::Workers* workPool = n >= LidParallelCells ? workers : nullptr;
    forLidBlocks(n, workPool, [&](int, int first, int last) {
        std::copy(ws.tangentVelocity.begin() + first, ws.tangentVelocity.begin() + last,
                  ws.bestTangentVelocity.begin() + first);
    });
}

void saveLidBestPicardState(LidMomentumWorkspace& ws, std::span<const LidStrain> rates,
                            std::vector<LidStrain>& bestRates, std::span<const double> lengths,
                            std::vector<double>& bestLengths, core::Workers* workers) {
    const int n = int(ws.tangentVelocity.size());
    ws.bestTangentVelocity.resize(size_t(n));
    bestRates.resize(size_t(n));
    bestLengths.resize(size_t(n));
    core::Workers* workPool = n >= LidParallelCells ? workers : nullptr;
    forLidBlocks(n, workPool, [&](int, int first, int last) {
        std::copy(ws.tangentVelocity.begin() + first, ws.tangentVelocity.begin() + last,
                  ws.bestTangentVelocity.begin() + first);
        std::copy(rates.begin() + first, rates.begin() + last, bestRates.begin() + first);
        std::copy(lengths.begin() + first, lengths.begin() + last, bestLengths.begin() + first);
    });
}

void restoreLidBestTangentVelocity(LidMomentumWorkspace& ws) {
    ws.tangentVelocity.swap(ws.bestTangentVelocity);
    ws.triStrain.clear();
}

std::span<const float> lidCellErrorSquared(const LidMomentumWorkspace& ws) {
    return ws.cellErrorSq;
}

void projectLidVelocity(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                        const LidMomentumWorkspace& ws, std::span<geometry::Vec3> velocity, core::Workers* workers) {
    core::Workers* workPool = grid.cells >= LidParallelCells ? workers : nullptr;
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            velocity[size_t(i)] = geometry.frame[size_t(i)].vector(ws.tangentVelocity[size_t(i)]);
    });
}

void solveLidMomentum(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                      std::span<const geometry::Vec3> target, std::span<geometry::Vec3> velocity, core::Workers* workers,
                      std::span<LidStrain> strain, std::span<const LidColumnStress> columnStress,
                      std::span<const geometry::Vec3> slabPull, const LidMomentumGeometry* prepared,
                      std::span<const double> basalDragScale) {
    if (!strain.empty() && strain.size() != target.size())
        throw std::invalid_argument("lid momentum fields do not match the grid");
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, prepared, basalDragScale);
    if (grid.cells == 0) return;
    const auto tempGeom = prepared ? std::shared_ptr<const LidMomentumGeometry>{} : prepareLidMomentumGeometry(grid, workers);
    const auto& geometry = prepared ? *prepared : *tempGeom;
    LidMomentumWorkspace ws;
    const auto& forcing = prepareLidMomentumForcing(grid, lengthSquared, target, columnStress, slabPull,
                                                    geometry, basalDragScale, workers, ws);
    solveLidMomentumPrepared(grid, lengthSquared, velocity, workers, strain, geometry, forcing, ws);
}

double lidMomentumForceError(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const geometry::Vec3> target, std::span<const geometry::Vec3> velocity, core::Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const geometry::Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale) {
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, &geometry, basalDragScale);
    if (grid.cells == 0) return 0.0;
    LidMomentumWorkspace ws;
    const auto& forcing = prepareLidMomentumForcing(grid, lengthSquared, target, columnStress, slabPull,
                                                    geometry, basalDragScale, workers, ws);
    return lidMomentumForceErrorPrepared(grid, lengthSquared, velocity, workers, geometry, forcing, ws);
}

} // namespace derivean::rheology
