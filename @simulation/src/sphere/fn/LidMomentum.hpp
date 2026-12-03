#pragma once

#include "geometry/type/Vec3.hpp"

#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::sim {
struct LidMomentumGeometry;
struct LidMomentumForcing;
struct LidMomentumWorkspace;

struct LidMomentumWorkspaceDeleter {
    void operator()(LidMomentumWorkspace* ws) const noexcept;
};
using LidMomentumWorkspacePtr = std::unique_ptr<LidMomentumWorkspace, LidMomentumWorkspaceDeleter>;

struct LidStrain {
    double strain{};
    double shear{};
    double divergence{}; // yr⁻¹, positive in extension / negative in compression (Anderson 1951)
};

struct LidColumnStress {
    double potential{};         // GPE per area divided by basal drag, converted to m²/yr
    double bulkLengthSquared{}; // m², the linear pressure response over this step
};

struct LidSolveOptions {
    double tolScale{1.0};            // Eisenstat-Walker linear tolerance multiplier (>= 1.0)
    bool rebuildPreconditioner{true}; // false reuses lagged SPD Galerkin V-cycle preconditioner
    bool reuseTangentVelocity{false}; // true skips Vec3 -> TangentVector projection
    bool writeBackVelocity{true};     // false keeps solved velocity in workspace tangent coordinates
    int* cgItersOut{nullptr};         // optional output of PCG iterations performed
    bool recoverShear{true};          // false omits shear sqrt during inner Picard passes (recovered once at exit)
};

// Allocates a reusable solve workspace whose lifetime is tied to the caller (no persistent thread_local RAM).
LidMomentumWorkspacePtr makeLidMomentumWorkspace();

// The geometry is reusable for solves on this same immutable grid.
std::shared_ptr<const LidMomentumGeometry> prepareLidMomentumGeometry(const grid::IcoGrid& grid, core::Workers* workers);

// Screening length squared (m²) is the integrated lid viscosity divided by
// reference basal drag. Zero marks an open cell. Target and warm start use m/yr.
// Optional rates in yr⁻¹ are area-weighted RMS invariants of the solved sheet.
// Slab pull is the integrated force in N applied at each attached contact host.
// Optional basalDragScale scales the local asthenospheric drag relative to BasalDrag.
void solveLidMomentum(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                      std::span<const geometry::Vec3> target, std::span<geometry::Vec3> velocity, core::Workers* workers,
                      std::span<LidStrain> strain = {}, std::span<const LidColumnStress> columnStress = {},
                      std::span<const geometry::Vec3> slabPull = {}, const LidMomentumGeometry* geometry = nullptr,
                      std::span<const double> basalDragScale = {});

// Peak area-normalized force error divided by the solver tolerance. A value
// at most one satisfies the force criterion for the supplied coefficients.
double lidMomentumForceError(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const geometry::Vec3> target, std::span<const geometry::Vec3> velocity, core::Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const geometry::Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale = {});

// Compressive membrane traction normal to each dual face, in N/m. The
// nonnegative output excludes the linearized column restoring pressure.
// When nodalPlasticFraction and localizedClosing/localizedOpening are supplied,
// also reports the excess plastic shortening and extension rates (m/yr) localized
// on each candidate fault relative to its flanking triangles (Buck et al. 2005;
// Gurnis et al. 2004; Li & Gurnis 2024).
void lidContactCompression(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                           std::span<const geometry::Vec3> velocity, std::span<double> compression,
                           const LidMomentumGeometry& geometry, core::Workers* workers,
                           std::span<const double> nodalPlasticFraction = {},
                           std::span<double> localizedClosing = {},
                           LidMomentumWorkspace* ws = nullptr,
                           bool reuseCachedState = false,
                           std::span<double> localizedOpening = {});

// Precompute step-invariant forcing (pressure gradients, bulk weights, RHS,
// basal drag, and force tolerance) once per rheological step so Picard passes
// and force-error checks reuse it without reassembling invariant terms.
const LidMomentumForcing& prepareLidMomentumForcing(const grid::IcoGrid& grid, std::span<const double> lidThickness,
                                                    std::span<const geometry::Vec3> target,
                                                    std::span<const LidColumnStress> columnStress,
                                                    std::span<const geometry::Vec3> slabPull,
                                                    const LidMomentumGeometry& geometry,
                                                    std::span<const double> basalDragScale, core::Workers* workers,
                                                    LidMomentumWorkspace& ws,
                                                    std::span<const double> passiveDragScale = {},
                                                    std::span<const double> triCompliance = {});

void solveLidMomentumPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                              std::span<geometry::Vec3> velocity, core::Workers* workers, std::span<LidStrain> strain,
                              const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                              LidMomentumWorkspace& ws, const LidSolveOptions& options = {});

double lidMomentumForceErrorPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                                     std::span<const geometry::Vec3> velocity, core::Workers* workers,
                                     const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                                     LidMomentumWorkspace& ws, bool reuseCachedState = false);

void saveLidBestTangentVelocity(LidMomentumWorkspace& ws, core::Workers* workers = nullptr);
void saveLidBestPicardState(LidMomentumWorkspace& ws, std::span<const LidStrain> rates,
                            std::vector<LidStrain>& bestRates, std::span<const double> lengths,
                            std::vector<double>& bestLengths, core::Workers* workers = nullptr);
void restoreLidBestTangentVelocity(LidMomentumWorkspace& ws);
void projectLidVelocity(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                        const LidMomentumWorkspace& ws, std::span<geometry::Vec3> velocity, core::Workers* workers);
void recoverLidShearRates(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                          const LidMomentumForcing& forcing, LidMomentumWorkspace& ws,
                          std::span<const double> lengthSquared, std::span<LidStrain> strain,
                          bool reuseCachedState, core::Workers* workers);

} // namespace derivean::sim
