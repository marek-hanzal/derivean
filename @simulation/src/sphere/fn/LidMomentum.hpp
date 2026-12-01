#pragma once

#include "geometry/type/Vec3.hpp"

#include <memory>
#include <span>

namespace derivean::sim {

class Workers;
struct IcoGrid;
struct LidMomentumGeometry;
struct LidMomentumForcing;
struct MgTransition;

struct LidStrain {
    double strain{};
    double shear{};
};

struct LidColumnStress {
    double potential{};         // GPE per area divided by basal drag, converted to m²/yr
    double bulkLengthSquared{}; // m², the linear pressure response over this step
};

// The geometry is reusable for solves on this same immutable grid.
std::shared_ptr<const LidMomentumGeometry> prepareLidMomentumGeometry(const IcoGrid& grid, Workers* workers);

// Screening length squared (m²) is the integrated lid viscosity divided by
// reference basal drag. Zero marks an open cell. Target and warm start use m/yr.
// Optional rates in yr⁻¹ are area-weighted RMS invariants of the solved sheet.
// Slab pull is the integrated force in N applied at each attached contact host.
// Optional basalDragScale scales the local asthenospheric drag relative to BasalDrag.
void solveLidMomentum(const IcoGrid& grid, std::span<const double> lengthSquared,
                      std::span<const Vec3> target, std::span<Vec3> velocity, Workers* workers,
                      std::span<LidStrain> strain = {}, std::span<const LidColumnStress> columnStress = {},
                      std::span<const Vec3> slabPull = {}, const LidMomentumGeometry* geometry = nullptr,
                      std::span<const double> basalDragScale = {});

// Peak area-normalized force error divided by the solver tolerance. A value
// at most one satisfies the force criterion for the supplied coefficients.
double lidMomentumForceError(const IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const Vec3> target, std::span<const Vec3> velocity, Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale = {});

// Compressive membrane traction normal to each dual face, in N/m. The
// nonnegative output excludes the linearized column restoring pressure.
// When nodalPlasticFraction and localizedClosing are supplied, also reports
// the excess plastic shortening rate (m/yr) localized on each candidate fault
// relative to its flanking triangles (Gurnis et al. 2004; Li & Gurnis 2024).
void lidContactCompression(const IcoGrid& grid, std::span<const double> lengthSquared,
                           std::span<const Vec3> velocity, std::span<double> compression,
                           const LidMomentumGeometry& geometry, Workers* workers,
                           std::span<const double> nodalPlasticFraction = {},
                           std::span<double> localizedClosing = {});

// Precompute step-invariant forcing (pressure gradients, bulk weights, RHS,
// basal drag, and force tolerance) once per rheological step so Picard passes
// and force-error checks reuse it without reassembling invariant terms.
const LidMomentumForcing& prepareLidMomentumForcing(const IcoGrid& grid, std::span<const double> lidThickness,
                                                    std::span<const Vec3> target,
                                                    std::span<const LidColumnStress> columnStress,
                                                    std::span<const Vec3> slabPull,
                                                    const LidMomentumGeometry& geometry,
                                                    std::span<const double> basalDragScale, Workers* workers,
                                                    std::span<const double> passiveDragScale = {});

void solveLidMomentumPrepared(const IcoGrid& grid, std::span<const double> lengthSquared,
                              std::span<Vec3> velocity, Workers* workers, std::span<LidStrain> strain,
                              const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing);

double lidMomentumForceErrorPrepared(const IcoGrid& grid, std::span<const double> lengthSquared,
                                     std::span<const Vec3> velocity, Workers* workers,
                                     const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing);

// Recover area-weighted RMS strain and shear rates (yr⁻¹) from a velocity field on solid triangles.
void recoverLidStrain(const IcoGrid& grid, std::span<const double> lidThickness,
                      std::span<const Vec3> velocity, std::span<LidStrain> strain,
                      const LidMomentumGeometry& geometry, Workers* workers);

// Nested L-1 (~223 km) mechanics geometry and transfer operators when grid.level >= 6,
// solving plate velocities at flexural scale with rigid-rotation-exact prolongation to L6+.
const LidMomentumGeometry* lidMomentumCoarseGeometry(const LidMomentumGeometry& geometry);
const IcoGrid& lidMomentumGrid(const LidMomentumGeometry& geometry);
const MgTransition& lidMomentumCoarseTransition(const LidMomentumGeometry& geometry);

} // namespace derivean::sim
