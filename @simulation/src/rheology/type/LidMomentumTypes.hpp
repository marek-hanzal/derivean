#pragma once

#include <memory>

namespace derivean::rheology {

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
    double tolScale{1.0};            // Eisenstat-Walker linear tolerance multiplier (>= 0.1)
    bool rebuildPreconditioner{true}; // false reuses lagged SPD Galerkin V-cycle preconditioner
    bool reuseTangentVelocity{false}; // true skips Vec3 -> TangentVector projection
    bool writeBackVelocity{true};     // false keeps solved velocity in workspace tangent coordinates
    int* cgItersOut{nullptr};         // optional output of PCG iterations performed
    bool recoverShear{true};          // false omits shear sqrt during inner Picard passes (recovered once at exit)
};

} // namespace derivean::rheology
